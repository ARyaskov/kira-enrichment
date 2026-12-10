#!/usr/bin/env python3
"""Measure seeded ORA BH behavior under correlated nulls and planted enrichment."""

import argparse
import json
import math
from pathlib import Path
from random import Random
from statistics import mean, stdev
from tempfile import TemporaryDirectory

from validate_go_release import run


POPULATION = 960
DRAW_SIZE = 48
FDR = 0.05


def independent_summary(values):
    return {
        "mean": mean(values),
        "monte_carlo_standard_error": stdev(values) / math.sqrt(len(values)),
    }


def scenario(binary, directory, trial_count, planted):
    rng = Random(1729 + planted)
    genes = [f"g{i:04}" for i in range(POPULATION)]
    pool = genes[36:] if planted else genes
    pathways = {}
    for cluster in range(10):
        base = set(rng.sample(pool, 16))
        rest = sorted(set(pool) - base)
        for member in range(6):
            pathways[f"null{cluster}_{member}"] = base | set(rng.sample(rest, 20))
    if planted:
        for member in range(10):
            pathways[f"alternative{member:02}"] = set(genes[:24]) | set(rng.sample(pool, 12))
    gmt = directory / "sets.gmt"
    universe = directory / "universe.txt"
    manifest = directory / "groups.tsv"
    db = directory / "oracle.kenrich"
    universe.write_text("\n".join(genes) + "\n", encoding="utf-8")
    gmt.write_text("".join("\t".join([name, "Synthetic pathway", *sorted(members)]) + "\n"
                           for name, members in pathways.items()), encoding="utf-8")
    groups = ["group\tgenes\tuniverse"]
    for trial in range(trial_count):
        foreground = rng.sample(genes, DRAW_SIZE)
        if planted:
            foreground = rng.sample(genes[:24], 18) + rng.sample(pool, DRAW_SIZE - 18)
        path = f"fg{trial:04}.txt"
        (directory / path).write_text("\n".join(foreground) + "\n", encoding="utf-8")
        groups.append(f"trial{trial:04}\t{path}\t{universe.name}")
    manifest.write_text("\n".join(groups) + "\n", encoding="utf-8")
    run(binary, "db", "build", "--species", "Synthetic fixture", "--taxonomy-id", "9606",
        "--genes", universe, "--gmt", gmt, "--resource-release", "calibration-v1", "--output", db)
    results = run(binary, "compare", "--db", db, "--manifest", manifest, "--adjust", "bh", "--threads", "4")
    assert len(results["groups"]) == trial_count
    false_discovery_proportions = []
    powers = []
    failures = 0
    for group in results["groups"]:
        rows = group["results"]
        assert {row["id"] for row in rows} == pathways.keys()
        assert all(row["family_size"] == len(pathways) for row in rows)
        discoveries = [row for row in rows if row["adjusted_p"] <= FDR]
        false_positives = sum(row["id"].startswith("null") for row in discoveries)
        false_discovery_proportions.append(false_positives / max(1, len(discoveries)))
        powers.append((len(discoveries) - false_positives) / 10)
        failures += sum(not math.isfinite(row["log_p"]) for row in rows)
    return {
        "truth": "ten enriched and sixty conservatively depleted terms" if planted else "sixty true hypergeometric nulls",
        "actual_replications": trial_count,
        "nominal_fdr": FDR,
        "empirical_fdr": independent_summary(false_discovery_proportions),
        "empirical_power": independent_summary(powers) if planted else None,
        "numerical_failures": failures,
        "tested_rows": trial_count * len(pathways),
        "seed": 1729 + planted,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--replications", type=int, default=128)
    args = parser.parse_args()
    if args.replications < 2:
        parser.error("replications must be at least two")
    with TemporaryDirectory(prefix="kira-calibrate-ora-") as tmp:
        directory = Path(tmp)
        null = directory / "null"
        signal = directory / "signal"
        null.mkdir()
        signal.mkdir()
        result = {
            "correlated_null": scenario(args.binary.resolve(), null, args.replications, False),
            "planted_signal": scenario(args.binary.resolve(), signal, args.replications, True),
        }
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
