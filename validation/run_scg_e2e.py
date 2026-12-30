#!/usr/bin/env python3
"""Exercise the public SCG export and independent native file controls."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "tests/fixtures"
GOLDEN = FIXTURES / "scg"
HEADERS = {
    "all_tested_genes.tsv": "gene_id gene_name status statistic log2_fold_change mean_group mean_reference pct_group pct_reference p_value p_adjusted neg_log10_p neg_log10_p_adjusted ora_eligible gsea_eligible selected_for_display z_score u_statistic auroc pvalue_method",
    "gene_universe.tsv": "gene_id ora_eligible gsea_eligible",
    "ranked_genes.tsv": "gene_id score",
    "excluded_genes.tsv": "gene_id method stage reason",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if path.name in HEADERS:
            assert rows.fieldnames == HEADERS[path.name].split(), path
        values = list(rows)
        assert all(None not in row and None not in row.values() for row in values)
        return values


class Run:
    def __init__(self, work):
        self.work = work.resolve()
        self.work.mkdir(parents=True)
        self.stages = []

    def __call__(self, *args):
        cmd = list(map(str, args))
        started = time.monotonic()
        result = subprocess.run(cmd, text=True, capture_output=True)
        if result.returncode:
            raise RuntimeError(f"{cmd} failed: {result.stderr[-2000:]}")
        self.stages.append(dict(command=cmd, seconds=time.monotonic() - started))
        return (
            json.loads(result.stdout)
            if result.stdout.strip().startswith(("{", "["))
            else result.stdout
        )


def mex(root, large=False):
    """Generate original integer MEX with symmetric effects and an invariant feature."""
    root.mkdir()
    lines, annotations, barcodes = [], ["barcode\tgroup\tbatch"], []
    size = 64 if large else 8
    for col in range(72 if large else 36):
        label = col % 3
        name = f"cell{col:03}"
        barcodes.append(name)
        annotations.append(f"{name}\t{'ABC'[label]}\tbatch {label}")
        i = col // 3
        counts = [
            1 + i % 3,
            2 + i % 2,
            1 + (i % 5),
            0,
            6 - (i % 5),
            4 - i % 3,
            3 - i % 2,
            1 + i % 3,
        ]
        for j in [(0, 1), (6, 7), (2, 4)][label]:
            counts[j] += 24
        if large:
            counts += [
                1 + (j * 17 + i * i + 7 * i * j) % 6 + 30 * (j % 3 == label)
                for j in range(8, size)
            ]
        lines.extend(f"{j} {col + 1} {n}" for j, n in enumerate(counts, 1) if n)
    (root / "matrix.mtx").write_text(
        f"%%MatrixMarket matrix coordinate integer general\n{size} {len(barcodes)} {len(lines)}\n"
        + "\n".join(lines)
        + "\n"
    )
    (root / "genes.tsv").write_text(
        "".join(f"g{j}\tg{j}\n" for j in range(1, size + 1))
    )
    (root / "barcodes.tsv").write_text("\n".join(barcodes) + "\n")
    (root / "metadata.tsv").write_text("\n".join(annotations) + "\n")


def inspect(bundle):
    manifest = load(bundle / "manifest.json")
    assert manifest["schema"] == "kira.scg.enrichment/1" and manifest["contrasts"]
    result = []
    for i, c in enumerate(manifest["contrasts"], 1):
        assert c["id"] == f"c{i:06}"
        d = bundle / "contrasts" / c["id"]
        assert set(c["artifacts"]) == set(HEADERS) | {"contrast_metadata.json"}
        for name, artifact in c["artifacts"].items():
            assert (
                bundle / artifact["path"] == d / name
                and digest(d / name) == artifact["sha256"]
            )
        m = load(d / "contrast_metadata.json")
        tabs = {name: table(d / name) for name in HEADERS}
        assert m["id"] == c["id"] and m["complete"] is True
        assert m["counts"]["attempted_tests"] == len(tabs["all_tested_genes.tsv"]) > 0
        assert m["counts"]["gsea_eligible"] == len(tabs["ranked_genes.tsv"])
        assert m["counts"]["selected_for_display"] == sum(
            row["selected_for_display"] == "true"
            for row in tabs["all_tested_genes.tsv"]
        )
        result.append((m, tabs))
    return result


def evidence(bundle):
    data = inspect(bundle)
    for m, tabs in data:
        del m["display_selection"], m["counts"]["selected_for_display"]
        for row in tabs["all_tested_genes.tsv"]:
            del row["selected_for_display"]
    return data


def results(root):
    index = load(root / "index.json")
    assert index and len(index) == load(root / "summary.json")["comparisons"]
    for path in root.rglob("*.json"):
        load(path)
    for path in root.rglob("*.tsv"):
        table(path)
    rows = {}
    expected_groups = []
    hits = []
    for item in index:
        path = root / item["path"]
        assert item == load(path / "summary.json")
        for link in re.findall(r'href="([^"]+)"', (path / "report.html").read_text()):
            assert link.startswith("#") or (path / link).is_file(), link
        key = (item["contrast"], item["direction"])
        assert key not in rows
        rows[key] = load(path / "results.json")
        assert len(rows[key]) == item["tested_terms"]
        method = item["method"]
        assert item["path"] == f"contrasts/{key[0]}/{method}/{key[1]}"
        universe = path / "effective_universe.tsv"
        assert digest(universe) == item["universe_sha256"]
        assert len(table(universe)) == item["universe_size"]
        identifiers = [(row["collection"], row["id"]) for row in rows[key]]
        selected = []
        for row, identity in zip(rows[key], identifiers):
            log = row["log_adjusted_p"]
            hit = log is not None and log <= math.log(0.05)
            expected_groups.append((*key, method, *identity, log, hit))
            if hit:
                hits.append((*key, method, *identity))
                selected.append(identity)
        assert len(selected) == item["significant_terms"]
        if method == "ora":
            assert item["foreground_size"] == len(table(path / "foreground.tsv"))
            for name, expected in (
                ("all_tested_terms", identifiers),
                ("significant_terms", selected),
            ):
                terms = table(path / f"{name}.tsv")
                assert [(r["collection"], r["term_id"]) for r in terms] == expected
                assert all(
                    (r["group"], r["direction"]) == key
                    and json.loads(r["reference"]) == item["reference"]
                    for r in terms
                )
        else:
            assert [
                (r["collection"], r["id"]) for r in table(path / "results.tsv")
            ] == identifiers
            assert [
                (r["collection"], r["id"])
                for r in load(path / "significant_pathways.json")
            ] == selected
            edges = [
                (r["collection"], r["id"], g["gene_id"], g["rank"])
                for r in rows[key]
                for g in r["leading_edge"]
            ]
            assert [
                (e["collection"], e["term_id"], e["gene_id"], int(e["rank"]))
                for e in table(path / "leading_edge.tsv")
            ] == edges
    actual = [
        (
            r["contrast"],
            r["direction"],
            r["method"],
            r["collection"],
            r["term_id"],
            float(r["log_adjusted_p"]) if r["log_adjusted_p"] else None,
            r["significant"] == "true",
        )
        for r in table(root / "pathway_by_group.tsv")
    ]
    assert actual == expected_groups
    occurrences = load(root / "significant_pathway_occurrence.json")
    assert sorted(
        (g["contrast"], g["direction"], o["method"], o["collection"], o["id"])
        for o in occurrences
        for g in o["groups"]
    ) == sorted(hits)
    return rows


def live(run, scg, en, db):
    w = run.work
    small = w / "mex"
    mex(small)
    common = [
        "--export-enrichment",
        "--taxonomy-id",
        9606,
        "--gene-id-namespace",
        "fixture",
        "--threads",
        1,
    ]

    def markers(out, *opts, group="group"):
        run(
            scg,
            "markers",
            "--input",
            small,
            "--metadata",
            small / "metadata.tsv",
            "--group-by",
            group,
            "--out",
            w / out,
            *common,
            *opts,
        )
        return w / out / "enrichment"

    pair = ["--method", "welch", "--group", "A", "--reference", "B"]
    bundle = markers("pair", *pair, "--top", 20)
    limited = markers("limited", *pair, "--top", 1, "--min-log2fc", 0.25)
    assert evidence(limited) == evidence(bundle)
    assert inspect(limited)[0][0]["counts"]["selected_for_display"] == 1
    multi = markers(
        "multi",
        "--method",
        "welch",
        "--group",
        '["A","batch 0"]',
        "--reference",
        '["B","batch 1"]',
        group="group,batch",
    )
    assert evidence(multi)[0][1] == evidence(bundle)[0][1]
    assert inspect(multi)[0][0]["group"]["members"][0]["labels"] == ["A", "batch 0"]
    pooled = markers(
        "pooled",
        "--group",
        "A",
        "--group",
        "B",
        "--reference",
        "C",
        "--pvalue-method",
        "asymptotic",
    )
    assert inspect(pooled)[0][0]["kind"] == "pooled"
    rest = markers("rest", "--pvalue-method", "asymptotic")
    assert len(inspect(rest)) == 3
    for b in [multi, limited, rest, pooled]:
        run(en, "validate-bundle", "--bundle", b, "--db", db, "--strict-universe")
    big = w / "large"
    mex(big, True)
    large_db = w / "large.kenrich"
    catalog = w / "catalog.tsv"
    catalog.write_text("".join(f"g{i}\n" for i in range(1, 65)))
    run(
        en,
        "db",
        "build",
        "--species",
        "Homo sapiens",
        "--taxonomy-id",
        9606,
        "--id-type",
        "fixture",
        "--resource-release",
        "synthetic-v1",
        "--gmt",
        FIXTURES / "sets.gmt",
        "--genes",
        catalog,
        "--output",
        large_db,
    )
    for name, extra in [
        ("integrated", []),
        ("projected", ["--config", w / "config.json"]),
    ]:
        (w / "config.json").write_text('{"marker_top": 1, "marker_min_log2fc": 0.0}')
        run(
            scg,
            "analyze",
            "--input",
            big,
            "--out",
            w / name,
            "--initial-min-genes",
            1,
            "--min-genes-exclusive",
            1,
            "--initial-min-cells",
            1,
            "--hvg-top",
            32,
            "--pca-components",
            5,
            "--dims",
            "1:4",
            "--neighbors",
            8,
            "--no-umap",
            "--no-h5ad",
            *common,
            *extra,
        )
        exported = w / name / "enrichment"
        assert len(inspect(exported)) >= 2
        run(
            en,
            "validate-bundle",
            "--bundle",
            exported,
            "--db",
            large_db,
            "--strict-universe",
        )
    assert evidence(w / "integrated/enrichment") == evidence(w / "projected/enrichment")
    run(
        en,
        "run",
        "--bundle",
        rest,
        "--db",
        db,
        "--contrast",
        "c000002",
        "--method",
        "both",
        "--max-marker-padj",
        0.05,
        "--min-size",
        1,
        "--out",
        w / "subset",
    )
    assert set(results(w / "subset")) == {("c000002", "both"), ("c000002", "signed")}
    # Recompute BH independently over every selected contrast, once per
    # method. Unresolved scores occupy a neutral slot in the sorted family.
    global_root = w / "global"
    run(
        en,
        "run",
        "--bundle",
        rest,
        "--db",
        db,
        "--method",
        "both",
        "--scope",
        "global",
        "--max-marker-padj",
        1,
        "--min-size",
        1,
        "--strict-universe",
        "--out",
        global_root,
    )
    all_rows = results(global_root)
    assert len(all_rows) == 6
    for direction, field in [("both", "log_p"), ("signed", "log_p_value")]:
        family = [
            row for (_, d), group in all_rows.items() if d == direction for row in group
        ]
        assert len(family) == 9
        family.sort(key=lambda row: row[field] if row[field] is not None else 0.0)
        adjusted = 0.0
        for rank in range(len(family), 0, -1):
            row = family[rank - 1]
            if row[field] is None:
                assert row["log_adjusted_p"] is None
                continue
            adjusted = min(adjusted, row[field] + math.log(len(family) / rank))
            assert math.isclose(
                row["log_adjusted_p"], adjusted, rel_tol=0, abs_tol=1e-12
            )
    return bundle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scg", type=Path)
    parser.add_argument("--enrich", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--regenerate", action="store_true")
    parser.add_argument("--fixture-only", action="store_true")
    args = parser.parse_args()
    if args.fixture_only == bool(args.scg) or (args.fixture_only and args.regenerate):
        parser.error("choose --scg BINARY or --fixture-only")
    contract = (HERE.parent / "docs/INTEROPERABILITY_WITH_KIRA_SCG.md").read_text(
        encoding="utf-8"
    )
    for filename, columns in HEADERS.items():
        assert f"`{filename}` — `{columns}`" in contract, (
            f"schema documentation drift: {filename}"
        )
    run = Run(args.work)
    w, en = run.work, args.enrich.resolve()
    db = w / "sets.kenrich"
    run(
        en,
        "db",
        "build",
        "--species",
        "Homo sapiens",
        "--taxonomy-id",
        9606,
        "--id-type",
        "fixture",
        "--resource-release",
        "synthetic-v1",
        "--gmt",
        FIXTURES / "sets.gmt",
        "--genes",
        FIXTURES / "universe.tsv",
        "--output",
        db,
    )
    bundle = GOLDEN
    if args.scg:
        bundle = live(run, args.scg.resolve(), en, db)
        if args.regenerate:
            shutil.copytree(bundle, GOLDEN, dirs_exist_ok=True)
        assert load(bundle / "manifest.json") == load(GOLDEN / "manifest.json"), (
            "producer drift"
        )
        assert inspect(bundle) == inspect(GOLDEN)
    source = ["--bundle", bundle, "--db", db, "--strict-universe"]
    audit = run(en, "validate-bundle", *source)
    assert audit["contrasts"][0]["mapping"]["unannotated"] == 1
    ora = [
        "--max-marker-padj",
        0.05,
        "--min-abs-log2fc",
        0.25,
        "--direction",
        "split",
        "--exclude-undefined",
    ]
    ranked = ["--gsea-method", "simple", "--seed", 42, "--permutations", 1000]

    def execute(name, method, *extra, threads=4):
        run(
            en,
            "run",
            *source,
            "--method",
            method,
            "--min-size",
            1,
            "--threads",
            threads,
            "--out",
            w / name,
            *extra,
        )
        return results(w / name)

    split = execute("ora", "ora", *ora)
    simple = execute("gsea", "gsea", *ranked)
    assert execute("combined", "both", *ora, *ranked, threads=1) == split | simple
    assert (
        execute("filtered", "both", "--max-marker-padj", 0, *ranked)[
            ("c000001", "signed")
        ]
        == simple[("c000001", "signed")]
    )
    execute("ml", "gsea", "--gsea-method", "multilevel", "--seed", 42)
    genes = ["g1", "g2", "g3", "g5", "g6", "g7", "g8"]
    universe = w / "background.tsv"
    universe.write_text("\n".join(genes) + "\n")
    for direction, fg, top in [("up", ["g1", "g2"], "A"), ("down", ["g7", "g8"], "B")]:
        path = w / f"{direction}.txt"
        path.write_text("\n".join(fg) + "\n")
        control = run(en, "ora", "--db", db, "--universe", universe, "--genes", path)[
            "results"
        ]
        assert control == split[("c000001", direction)]
        term = next(r for r in control if r["id"] == top)
        assert (
            term["genes"] == fg
            and term["family_size"] == 3
            and math.isclose(term["p_value"], 1 / 21)
        )
    rank = bundle / "contrasts/c000001/ranked_genes.tsv"
    ranked_genes = table(rank)
    assert {row["gene_id"] for row in ranked_genes} == set(genes)
    assert {row["gene_id"] for row in ranked_genes if float(row["score"]) > 0} == {
        "g1",
        "g2",
    }
    assert {row["gene_id"] for row in ranked_genes if float(row["score"]) < 0} == {
        "g7",
        "g8",
    }
    control = run(
        en,
        "gsea",
        "--db",
        db,
        "--universe",
        universe,
        "--ranking",
        rank,
        "--min-size",
        1,
        "--seed",
        42,
        "--permutations",
        1000,
    )["results"]
    assert control == simple[("c000001", "signed")]
    for r in control:
        if r["id"] in ("A", "B"):
            assert {g["gene_id"] for g in r["leading_edge"]} == (
                {"g1", "g2"} if r["id"] == "A" else {"g7", "g8"}
            )
    report = {"producer": "live" if args.scg else "fixture only", "stages": run.stages}
    (w / "run.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["producer"], len(run.stages), "successful commands")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("validation requires Python assertions")
    main()
