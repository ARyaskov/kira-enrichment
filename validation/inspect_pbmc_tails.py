#!/usr/bin/env python3
"""Diagnose predeclared PBMC3k comparator failures without altering the acceptance gate."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from run_scg_e2e import load, table


def rounded(value):
    return np.copysign(np.floor(abs(value) * 2**42 + 0.5), value)


def independent_draws(weights, size, observations, rng, draws):
    """Uniform iid tuples conditioned on distinct positions give uniform subsets."""
    tails = np.zeros(len(observations), dtype=np.int64)
    extreme = tails.copy()
    count = 0
    while count < draws:
        ranks = np.sort(rng.integers(len(weights), size=(65536, size)), axis=1)
        ranks = ranks[(np.diff(ranks, axis=1) != 0).all(axis=1)][: draws - count]
        count += len(ranks)
        selected = weights[ranks]
        selected[selected.sum(axis=1) == 0] = 1
        cumulative = np.cumsum(selected, axis=1)
        cumulative /= cumulative[:, -1:]
        missed = (ranks - np.arange(size)) / (len(weights) - size)
        high = np.max(cumulative - missed, axis=1)
        before = np.column_stack((np.zeros(len(ranks)), cumulative[:, :-1]))
        low = np.min(before - missed, axis=1)
        score = rounded(
            np.where(
                np.abs(high + low) <= 32 * np.finfo(float).eps,
                0,
                np.where(high > -low, high, low),
            )
        )
        for i, observed in enumerate(observations):
            signed = score * np.sign(observed)
            tails[i] += np.count_nonzero(signed > 0)
            extreme[i] += np.count_nonzero(signed >= abs(rounded(observed)))
    for hits, trials in zip(extreme.tolist(), tails.tolist()):
        p = hits / trials
        z = 1.96
        center = p + z * z / (2 * trials)
        half = z * math.sqrt((p * (1 - p) + z * z / (4 * trials)) / trials)
        yield dict(
            draws=count,
            sign_draws=trials,
            extreme=hits,
            estimate=p,
            wilson95=[
                (center - half) / (1 + z * z / trials),
                (center + half) / (1 + z * z / trials),
            ],
        )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--draws", type=int, default=20_000_000)
    args = cli.parse_args()
    report = {"numpy": np.__version__, "seed": 77839, "failures": []}
    for path in sorted(args.work.glob("ref-*/comparison.json")):
        key = path.parent.name[4:]
        scenario = load(path)["scenario_results"]["matched_inputs"]
        ranking = table(
            args.work / "scg/enrichment/contrasts" / key / "ranked_genes.tsv"
        )
        weights = np.abs([float(row["score"]) for row in ranking])
        for check in scenario["results"]:
            if check["status"] != "fail" or check["comparison"] not in (
                "fgsea_simple",
                "fgsea_multilevel",
            ):
                continue
            method = check["comparison"].removeprefix("fgsea_")
            native = load(path.parent / "matched_inputs" / f"gsea-{method}.stdout")[
                "results"
            ]
            mismatches = {
                r["term"]
                for r in check["rows"]
                if "p" in r and not (r["p"]["pass"] and r["nes"]["pass"])
            }
            for size in sorted(
                {r["effective_size"] for r in native if r["id"] in mismatches}
            ):
                rows = [
                    r
                    for r in native
                    if r["id"] in mismatches and r["effective_size"] == size
                ]
                rng = np.random.default_rng([report["seed"], int(key[1:]), size])
                draws = independent_draws(
                    weights, size, [r["es"] for r in rows], rng, args.draws
                )
                for row, diagnostic in zip(rows, draws):
                    refs = [
                        dict(
                            seed=r["seed"],
                            p=r["reference_p"],
                            log2err=r["reference_log2err"],
                            passed=r["p"]["pass"] and r["nes"]["pass"],
                        )
                        for r in check["rows"]
                        if r["term"] == row["id"] and "p" in r
                    ]
                    report["failures"].append(
                        dict(
                            contrast=key,
                            method=method,
                            term=row["id"],
                            size=size,
                            es=row["es"],
                            route=row["inference_route"],
                            native=row["p_value"],
                            fgsea=refs,
                            independent=diagnostic,
                        )
                    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
