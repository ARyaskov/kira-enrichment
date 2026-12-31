#!/usr/bin/env python3
"""Benchmark matched-input ORA and preranked GSEA against independent R engines."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import subprocess
import tempfile

from run import host, measure, summarize

SEED = 42
MIN_SIZE = 5
GENES = 4096
TERMS = 480


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture(root):
    keys = [f"g{i:05}" for i in range(GENES)]
    rng = random.Random(579414)
    universe = sorted(rng.sample(keys, 3 * GENES // 4))
    foreground = sorted(rng.sample(universe, 108))
    rest = sorted(set(universe).difference(foreground))
    permutation = rng.sample(keys, len(keys))
    datasets = {
        "genes.tsv": keys,
        "background.tsv": universe,
        "foreground.tsv": foreground,
        # Small integral ranks are exactly representable after fgsea rescales
        # them to integer weights. This aligns the relative hit weights.
        "ranking.rnk": [f"{gene}\t{i - GENES // 2}"
                        for i, gene in enumerate(permutation)],
        "sets.gmt": [],
    }
    for i in range(TERMS):
        dictionary = rest if i % 13 == 0 else keys
        members = rng.sample(dictionary, 8 + i % 39)
        datasets["sets.gmt"].append("\t".join([f"t{i:05}", "Synthetic set", *sorted(members)]))
    for filename, rows in datasets.items():
        (root / filename).write_text("\n".join(rows) + "\n", encoding="utf-8")
    return {name: digest(root / name) for name in datasets}


def keyed(rows):
    index = {row.get("id", row.get("term")): row for row in rows}
    assert None not in index and len(index) == len(rows)
    return index


def compare_ora(native, external):
    a = keyed(native)
    b = keyed(external)
    assert a.keys() == b.keys(), (a.keys() - b.keys(), b.keys() - a.keys())
    worst = {"log_p": 0.0, "adjusted_p": 0.0}
    zero = 0
    for term, native_row in a.items():
        ref = b[term]
        assert native_row["effective_size"] == ref["size"], term
        assert native_row["overlap"] == ref["overlap"], term
        assert native_row["genes"] == ref["genes"], term
        assert (native_row["adjusted_p"] <= .05) == (ref["adjusted_p"] <= .05), term
        zero += ref["overlap"] == 0
        for name, limit in [("log_p", 1e-9), ("adjusted_p", 1e-12)]:
            delta = abs(native_row[name] - ref[name])
            assert delta <= limit, (term, name, delta)
            worst[name] = max(worst[name], delta)
    return {"terms": len(a), "zero_overlap_terms": zero, "maximum_absolute_error": worst}


def compare_gsea(native, external, permutations):
    a = keyed(native)
    b = keyed(external)
    assert a.keys() == b.keys(), (a.keys() - b.keys(), b.keys() - a.keys())
    worst = {"es": 0.0, "nes": 0.0, "p": 0.0, "p_tolerance_fraction": 0.0}
    unresolved = []
    for term, row in a.items():
        ref = b[term]
        assert row["effective_size"] == ref["size"], term
        assert abs(row["es"] - ref["es"]) <= 1e-12, term
        assert [g["gene_id"] for g in row["leading_edge"]] == ref["leading_edge"], term
        worst["es"] = max(worst["es"], abs(row["es"] - ref["es"]))
        if any(x is None for x in (row["p_value"], row["nes"], ref["p"], ref["nes"])):
            unresolved.append(term)
            continue
        pa, pb = row["p_value"], ref["p"]
        native_draws = max(1, row["tail_samples"])
        reference_draws = max(1, round((ref["extremes"] + 1) / pb) - 1)
        combined = (pa * native_draws + pb * reference_draws) / (native_draws + reference_draws)
        limit = 4 * math.sqrt(combined * (1 - combined) * (1 / native_draws + 1 / reference_draws))
        limit += 2 / min(native_draws, reference_draws)
        delta = abs(pa - pb)
        assert delta <= limit, (term, "p", delta, limit)
        nes = abs(row["nes"] - ref["nes"])
        assert nes <= 0.08 * math.sqrt(20000 / permutations), (term, "NES", nes)
        worst.update(p=max(worst["p"], delta), nes=max(worst["nes"], nes),
                     p_tolerance_fraction=max(worst["p_tolerance_fraction"], delta / limit))
    assert not unresolved, unresolved
    return {"terms": len(a), "unresolved": len(unresolved), "maximum_absolute_error": worst}


def run_external(root, args):
    command = [args.rscript, "--vanilla", str(Path(__file__).with_suffix(".R")), str(root),
               str(args.repetitions), str(args.permutations), str(MIN_SIZE), str(SEED)]
    data, usage = measure(command, root)
    result = json.loads(data)
    result["process_total"] = usage
    return result


def run_native(root, args):
    binary = str(args.binary.resolve())
    snapshot = root / "sets.kenrich"
    build = [binary, "db", "build", "--species", "Synthetic human", "--taxonomy-id", "9606",
             "--id-type", "fixture", "--resource-release", "benchmark-fixture-v1",
             "--gmt", str(root / "sets.gmt"), "--genes", str(root / "genes.tsv"),
             "--output", str(snapshot)]
    _, build_usage = measure(build, root)
    common = ["--db", str(snapshot), "--db-access", "owned", "--min-size", str(MIN_SIZE),
              "--max-size", "500", "--adjust", "bh", "--threads", "1"]
    subsets = {
        "ora": ["ora", *common, "--universe", str(root / "background.tsv"),
                "--genes", str(root / "foreground.tsv")],
        "gsea": ["gsea-simple", *common, "--universe", str(root / "genes.tsv"),
                 "--ranking", str(root / "ranking.rnk"), "--seed", str(SEED),
                 "--permutations", str(args.permutations)],
    }
    native = {"build_process": build_usage, "snapshot_sha256": digest(snapshot),
              "snapshot_bytes": snapshot.stat().st_size, "snapshot_access": "owned"}
    for name, argv in subsets.items():
        samples = []
        reference_result = None
        for iteration in range(args.repetitions + 1):
            profile = root / f"profile-{name}-{iteration}.json"
            output, metrics = measure([binary, *argv, "--profile-json", str(profile)], root)
            rows = json.loads(output)["results"]
            assert reference_result is None or reference_result == rows, name
            reference_result = rows
            metrics["profile"] = json.loads(profile.read_text(encoding="utf-8"))
            if iteration:
                samples.append(metrics)
        native[name] = {"rows": reference_result, "samples": samples}
    return native


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=7)
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--revision", help="source revision used for the native binary")
    args = parser.parse_args()
    if args.repetitions < 1 or args.permutations < 100:
        parser.error("positive repetitions and at least 100 draws are required")
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="kira-external-performance-") as work:
        root = Path(work)
        hashes = fixture(root)
        native = run_native(root, args)
        external = run_external(root, args)
        checks = {}
        for method in ("ora", "gsea"):
            native_rows = native[method].pop("rows")
            external_rows = external[method].pop("rows")
            checks[method] = (compare_ora(native_rows, external_rows) if method == "ora"
                              else compare_gsea(native_rows, external_rows, args.permutations))
            native[method]["summary"] = summarize(native[method]["samples"], [
                "process_wall_s", "process_user_s", "process_system_s", "peak_rss_kib",
            ])
            external[method]["summary"] = summarize(external[method]["samples"], ["with_rows_seconds"])
    report = {"host": host(), "python_version": platform.python_version(),
              "native_binary_sha256": digest(args.binary), "native_revision": args.revision,
              "native_version": subprocess.check_output([args.binary, "--version"], text=True).strip(),
              "fixture_sha256": hashes, "genes": GENES, "input_terms": TERMS,
              "ora_background": 3 * GENES // 4, "ora_foreground": 108,
              "permutations": args.permutations, "seed": SEED, "repetitions": args.repetitions,
              "scientific_comparison": checks, "native": native, "external": external}
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
