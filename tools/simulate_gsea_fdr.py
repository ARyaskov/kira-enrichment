#!/usr/bin/env python3
"""Estimate GSEA-wide FDR and power under declared synthetic ground truth."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
import math
from pathlib import Path
import platform
import random
from statistics import mean, stdev
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from calibrate_gsea_multilevel import Study, prepare, wilson
from validate_go_release import run, sha256


@dataclass(frozen=True)
class Scenario:
    name: str
    scores: tuple[int, ...]
    exponent: float
    direction: str
    sizes: tuple[int, ...]
    overlap: int
    alternatives: int
    evaluation_budget: int


SCENARIOS = (
    Scenario("independent_null", tuple(range(768, -768, -1)), 0.0, "standard",
             (16, 34, 96, 180), 0, 0, 2_000_000),
    Scenario("overlapping_null_tied", tuple((768 - index) // 8 for index in range(1536)),
             0.5, "standard", (18, 40, 94, 180), 7, 0, 2_000_000),
    Scenario("mixed_tied_signed", tuple((385 - index) // 3 for index in range(768)),
             1.0, "standard", (12, 30, 90, 205), 6, 6, 2_000_000),
    Scenario("mixed_unbalanced_bounded", tuple([*range(1424, 0, -2), *range(0, -56, -1)]),
             2.0, "positive", (18, 44, 110, 200), 7, 6, 900),
)
ALPHA = 0.05
NULL_TERMS = 24
SEED_START = 800_000
DATA_SEED_START = 0x133732D50000


def memberships(scenario, seed):
    rng = random.Random(seed)
    ranking_positions = list(range(len(scenario.scores)))
    rng.shuffle(ranking_positions)
    common = ranking_positions[:scenario.overlap]
    others = ranking_positions[scenario.overlap:]
    sets = {}
    for index in range(NULL_TERMS):
        size = scenario.sizes[index % len(scenario.sizes)]
        sets[f"null_{index:03d}"] = tuple(sorted(common + rng.sample(others, size - len(common))))
    for index in range(scenario.alternatives):
        size = scenario.sizes[index % len(scenario.sizes)]
        # Alternate positive and negative enrichments for the two-sided score.
        negative = scenario.direction == "standard" and index % 2 == 1
        sign = -1 if negative else 1
        signal = [position * sign % len(ranking_positions) for position in range(1, size // 2 + 1)]
        background = [position for position in others if position not in signal]
        hits = signal + rng.sample(background, size - len(signal))
        sets[f"signal_{index:03d}"] = tuple(sorted(hits))
    return sets


def bh(log_p):
    """Independent log-scale BH reference retaining unresolved terms at p=1."""
    order = sorted(range(len(log_p)), key=lambda index: log_p[index] or 0.0)
    adjusted = [0.0] * len(order)
    smallest = 0.0
    for rank, index in reversed(list(enumerate(order, start=1))):
        smallest = min(smallest, (log_p[index] or 0.0) + math.log(len(order) / rank))
        adjusted[index] = smallest
    return adjusted


def trial(binary, root, scenario, data_seed, estimate_seed):
    sets = memberships(scenario, data_seed)
    fixture = Study(scenario.name, scenario.scores, scenario.exponent, scenario.direction, sets)
    args = prepare(binary, root, fixture)
    # prepare defaults to adjustment none for comparison against the exact null.
    args[-1] = "bh"
    evidence = {}
    for method in ("simple", "multilevel"):
        extra = []
        if method == "multilevel":
            extra += ["--multilevel-max-evaluations", str(scenario.evaluation_budget)]
        rows = run(binary, f"gsea-{method}", *args, "--seed", str(estimate_seed), *extra)["results"]
        assert len(rows) == len(sets) and {row["id"] for row in rows} == sets.keys()
        raw = [row["log_p_value"] for row in rows]
        rejected = []
        for row, expected in zip(rows, bh(raw)):
            if row["log_p_value"] is None:
                assert row["log_adjusted_p"] is None, row
            else:
                assert math.isclose(row["log_adjusted_p"], expected, abs_tol=1e-12, rel_tol=0.0), row
                if expected <= math.log(ALPHA):
                    rejected.append(row["id"])
        true_positive = sum(term.startswith("signal_") for term in rejected)
        false_positive = len(rejected) - true_positive
        evidence[method] = {
            "false_discovery_proportion": false_positive / max(len(rejected), 1),
            "power": true_positive / scenario.alternatives if scenario.alternatives else None,
            "discoveries": len(rejected),
            "null_rejections": false_positive,
            "signal_rejections": true_positive,
            "unresolved": raw.count(None),
            "outcomes": Counter(row["computation_outcome"] for row in rows),
            "distinct_multilevel_score_evaluations": sum(
                row["evaluations"] for row in rows if not row["reused_multilevel_estimate"]
            ),
        }
    return evidence


def aggregate(rows, hypotheses):
    def metric(key):
        values = [row[key] for row in rows if row[key] is not None]
        return {"mean": mean(values), "mcse": stdev(values) / len(values)**0.5} if len(values) > 1 else None

    classified = sum((row["outcomes"] for row in rows), Counter())
    discoveries = sum(row["discoveries"] > 0 for row in rows)
    return {
        "trial_count": len(rows),
        "hypotheses_per_trial": hypotheses,
        "fdr": metric("false_discovery_proportion"),
        "power": metric("power"),
        "mean_discoveries": mean(row["discoveries"] for row in rows),
        "any_discovery_trials": discoveries,
        "any_discovery_wilson": wilson(discoveries, len(rows)),
        "null_rejections": sum(row["null_rejections"] for row in rows),
        "signal_rejections": sum(row["signal_rejections"] for row in rows),
        "unresolved": sum(row["unresolved"] for row in rows),
        "outcomes": dict(classified),
        "distinct_multilevel_score_evaluations": sum(row["distinct_multilevel_score_evaluations"] for row in rows),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--suite", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--trials", type=int, help="number of independent trials per scenario")
    args = parser.parse_args()
    count = args.trials if args.trials is not None else (8 if args.suite == "smoke" else 128)
    if not 2 <= count <= 10_000:
        parser.error("--trials must be in [2, 10000]")
    start = perf_counter()
    binary = args.binary.resolve()
    summary = {
        "suite": args.suite,
        "tool_version": subprocess.check_output([binary, "--version"], text=True).strip(),
        "binary_sha256": sha256(binary),
        "platform": platform.platform(),
        "alpha": ALPHA,
        "adjustment": "BH",
        "ground_truth": (
            "Each null membership is marginally uniform over all ranking positions. "
            "Shared randomly placed hits induce dependence without changing the marginal competitive null. "
            "Signal sets deliberately concentrate half their members in the top or bottom ranked tail. "
            "Null sets may include signal genes by chance. "
            "Unresolved sets retain their family slots and never count as discoveries."
        ),
        "point_estimates": (
            "FDR is the mean per-trial false rejection count divided by max(total rejections, 1). "
            "Power includes unresolved true alternatives in the denominator. "
            "MCSE uses independent trials as the sampling unit."
        ),
        "status": "experimental_diagnostics",
        "scenarios": {},
    }
    for index, scenario in enumerate(SCENARIOS):
        accumulation = {"simple": [], "multilevel": []}
        for offset in range(count):
            offset_seed = index * 10_000 + offset
            with TemporaryDirectory(prefix="kira-gsea-fdr-") as directory:
                evidence = trial(binary, Path(directory) / "inputs", scenario,
                                 DATA_SEED_START + offset_seed, SEED_START + offset_seed)
            for method in evidence:
                accumulation[method].append(evidence[method])
        summary["scenarios"][scenario.name] = {
            "ranking_size": len(scenario.scores),
            "rank_score_ties": len(scenario.scores) - len(set(scenario.scores)),
            "direction": scenario.direction,
            "weight_exponent": scenario.exponent,
            "sizes": scenario.sizes,
            "common_null_hits": scenario.overlap,
            "null_terms": NULL_TERMS,
            "alternative_terms": scenario.alternatives,
            "evaluation_budget": scenario.evaluation_budget,
            "data_seed_range": [DATA_SEED_START + index * 10_000, DATA_SEED_START + index * 10_000 + count - 1],
            "estimator_seed_range": [SEED_START + index * 10_000, SEED_START + index * 10_000 + count - 1],
            "methods": {name: aggregate(rows, NULL_TERMS + scenario.alternatives)
                        for name, rows in accumulation.items()},
        }
    summary["wall_seconds"] = perf_counter() - start
    print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
