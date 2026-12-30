#!/usr/bin/env python3
"""Offline, pinned PBMC3k validation. Large data and raw outputs stay in a fresh work directory."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import time

from run_scg_e2e import HERE, digest, load, table, results

ARCHIVE = "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
SIGNATURES = "9049f0a462d5d28b9ccd8a1e1e1e49971f5c776ef57accae7018ab5ddd7bbe3d"
LICENSE = "8a162442087281e9d2711ea65bdf2d467eb8cc4141b125a231410ca2099221e1"


def resource(path, expected):
    if digest(path) != expected:
        raise ValueError(f"incorrect digest for {path}")


def prepare(w, archive, signatures, license_path):
    resource(archive, ARCHIVE)
    resource(signatures, SIGNATURES)
    resource(license_path, LICENSE)
    with tarfile.open(archive) as inputs:
        inputs.extractall(w, filter="data")
    mex = w / "filtered_gene_bc_matrices/hg19"
    symbols = defaultdict(list)
    ids = set()
    with (mex / "genes.tsv").open() as stream:
        for key, symbol in csv.reader(stream, delimiter="\t"):
            assert re.fullmatch(r"ENSG[0-9]{11}", key) and key not in ids, key
            ids.add(key)
            symbols[symbol].append(key)
    catalog = w / "genes.tsv"
    catalog.write_text("".join(g + "\n" for g in sorted(ids)))
    sets = defaultdict(set)
    unknown = []
    for row in table(signatures):
        assert row["species"] == "human"
        if float(row["weight"]) <= 0:
            continue
        symbol = row["gene"]
        if len(symbols[symbol]) != 1:
            unknown.append(symbol)
            continue
        sets[row["label"]].add(symbols[symbol][0])
    gmt = w / "human.gmt"
    gmt.write_text(
        "".join(
            "\t".join([term.replace(" ", "_"), term, *sorted(genes)]) + "\n"
            for term, genes in sorted(sets.items())
        )
    )
    assert len(sets) > 0
    return (
        mex,
        catalog,
        gmt,
        dict(
            archive_sha256=ARCHIVE,
            signatures_sha256=SIGNATURES,
            license_sha256=LICENSE,
            license="MIT",
            taxonomy_id=9606,
            catalog_genes=len(ids),
            signatures=len(sets),
            annotated=len(set.union(*sets.values())),
            unknown_or_ambiguous_symbols=unknown,
            catalog_sha256=digest(catalog),
            gmt_sha256=digest(gmt),
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["scg", "enrich", "work", "archive", "signatures", "license"]:
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--references", action="store_true")
    parser.add_argument("--high-precision", action="store_true",
                        help="Increase both multilevel sampling budgets for a separate sensitivity run")
    args = parser.parse_args()
    if args.high_precision and not args.references:
        parser.error("--high-precision requires --references")
    w = args.work.resolve()
    w.mkdir(parents=True)
    scg, en = args.scg.resolve(), args.enrich.resolve()
    mex, catalog, gmt, resources = prepare(
        w, args.archive, args.signatures, args.license
    )
    report = dict(
        resources=resources,
        stages=[],
        seed=42,
        versions={},
        comparisons=[],
        references={},
        high_precision=args.high_precision,
        binary_sha256={b.name: digest(b) for b in (en, scg)},
    )
    out = w / "pbmc3k.json"

    def measure(name, *command, allow_failure=False):
        cmd = list(map(str, command))
        log = w / (name + ".log")
        start = time.monotonic()
        with log.open("w") as stream:
            with subprocess.Popen(
                cmd, stdout=stream, stderr=subprocess.STDOUT
            ) as child:
                _, status, usage = os.wait4(child.pid, 0)
                child.returncode = os.waitstatus_to_exitcode(status)
        rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
        report["stages"].append(
            dict(
                stage=name,
                command=cmd,
                exit=child.returncode,
                seconds=time.monotonic() - start,
                peak_rss_bytes=rss,
                work_bytes_after=sum(
                    p.stat().st_size for p in w.rglob("*") if p.is_file()
                ),
            )
        )
        out.write_text(json.dumps(report, indent=2) + "\n")
        if child.returncode and not allow_failure:
            raise RuntimeError(log.read_text()[-1800:])
        return log

    for binary in (scg, en):
        report["versions"][binary.name] = subprocess.check_output(
            [binary, "--version"], text=True
        ).strip()
    db = w / "human.kenrich"
    measure(
        "database",
        en,
        "db",
        "build",
        "--species",
        "Homo sapiens",
        "--taxonomy-id",
        9606,
        "--id-type",
        "ensembl",
        "--genes",
        catalog,
        "--gmt",
        gmt,
        "--resource-release",
        "kira-scg-42dca09-positive",
        "--resource-license",
        "MIT",
        "--output",
        db,
    )
    measure(
        "analyze",
        scg,
        "analyze",
        "--input",
        mex,
        "--out",
        w / "scg",
        "--coerce-integral-counts",
        "--threads",
        4,
        "--seed",
        42,
        "--dims",
        "1:10",
        "--signatures",
        args.signatures.resolve(),
        "--no-h5ad",
        "--export-enrichment",
        "--taxonomy-id",
        9606,
        "--gene-id-namespace",
        "ensembl",
    )
    bundle = w / "scg/enrichment"
    source = ["--bundle", bundle, "--db", db, "--strict-universe"]
    audit = load(measure("validate", en, "validate-bundle", *source))
    assert len(audit["contrasts"]) >= 2
    report["coverage"] = [
        dict(
            contrast=c["metadata"]["id"],
            counts=c["metadata"]["counts"],
            mapping=c["mapping"],
            exclusions=c["metadata"]["exclusions"],
            ties=c["tied_adjacent_ranks"],
        )
        for c in audit["contrasts"]
    ]
    for name, threads in [("combined", 4), ("repeat", 1)]:
        measure(
            name,
            en,
            "run",
            *source,
            "--out",
            w / name,
            "--method",
            "both",
            "--direction",
            "up",
            "--max-marker-padj",
            0.05,
            "--min-abs-log2fc",
            0.25,
            "--exclude-undefined",
            "--min-size",
            1,
            "--max-size",
            500,
            "--threads",
            threads,
            "--permutations",
            1000,
            "--seed",
            42,
            "--fdr",
            0.05,
            "--adjust",
            "bh",
        )
    rows = results(w / "combined")
    assert rows == results(w / "repeat")
    report["repeat_identical"] = True
    report["comparisons"] = [
        {
            k: v
            for k, v in item.items()
            if k
            in (
                "contrast",
                "direction",
                "universe_size",
                "foreground_size",
                "tested_terms",
                "significant_terms",
                "unresolved_terms",
                "exclusions",
                "status",
            )
        }
        for item in load(w / "combined/index.json")
    ]
    for c in report["coverage"]:
        key = c["contrast"]
        if "example" not in report and rows[key, "up"]:
            report["example"] = dict(
                contrast=key,
                term=min(rows[key, "up"], key=lambda r: (-r["overlap"], r["id"])),
                family=sorted(r["id"] for r in rows[key, "up"]),
            )
        if args.references:
            ora = w / "combined/contrasts" / key / "ora/up"
            dest = w / ("ref-" + key)
            config = [
                "--strict",
                "--db",
                db,
                "--gmt",
                gmt,
                "--ranking",
                bundle / "contrasts" / key / "ranked_genes.tsv",
                "--min-size",
                1,
                "--max-size",
                500,
                "--permutations",
                1000,
            ]
            if args.high_precision:
                config.append("--high-precision")
            if rows[key, "up"]:
                config.extend(
                    [
                        "--foreground",
                        ora / "foreground.tsv",
                        "--universe",
                        ora / "effective_universe.tsv",
                    ]
                )
            measure(
                "ref-" + key,
                sys.executable,
                "-B",
                HERE / "references/run.py",
                "--binary",
                en,
                "--work",
                dest,
                *config,
                allow_failure=True,
            )
            summary = load(dest / "comparison.json")
            report["references"][key] = summary["totals"]
            record = summary["scenario_results"]["matched_inputs"]
            checks = report.setdefault("comparators", {})[key] = {}
            for row in record["results"]:
                label = row["comparison"]
                if label in ("fgsea_simple", "fgsea_multilevel") and "rows" in row:
                    fields = (
                        "status",
                        "compared",
                        "unresolved",
                        "significant_matches",
                        "p_rank_correlations",
                    )
                    stats = {field: row.get(field) for field in fields}
                    stats["total"] = len(row["rows"])
                    pairs = [pair for pair in row["rows"] if "p" in pair]
                    for field in ("es", "nes", "p"):
                        worst = max(
                            pairs,
                            key=lambda pair: pair[field]["absolute_error"],
                            default=None,
                        )
                        if worst:
                            stats["worst_" + field] = dict(
                                worst[field], term=worst["term"], seed=worst["seed"]
                            )
                    checks[label] = stats
                elif row["status"] != "pass":
                    checks[label] = {
                        field: row[field]
                        for field in ("status", "reason")
                        if field in row
                    }
    report["total_checks"] = dict(
        sum((Counter(t) for t in report["references"].values()), Counter())
    )
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(out)
    return int(any(s["exit"] for s in report["stages"]))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("validation requires Python assertions")
    sys.exit(main())
