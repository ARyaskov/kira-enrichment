#!/usr/bin/env python3
"""Calibrate public multilevel GSEA against independently enumerated exact tails."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import mean, median, stdev
from tempfile import TemporaryDirectory

from validate_go_release import run


@dataclass(frozen=True)
class Study:
    name: str
    ranks: tuple[int, ...]
    weight: int | float
    direction: str
    sets: dict[str, tuple[int, ...]]


LINEAR = tuple(range(12, -12, -1))
TIED = (8,) * 3 + (5,) * 4 + (1,) * 3 + (0,) * 4 + (-1,) * 3 + (-4,) * 4 + (-7,) * 3
STUDIES = (
    Study("unweighted_signed", LINEAR, 0, "standard", {
        "TopFour": (0, 1, 2, 3),
        "BottomFour": (20, 21, 22, 23),
        "NearTail": (0, 1, 2, 7),
        "Balanced": (0, 1, 22, 23),
    }),
    Study("unweighted_positive", LINEAR, 0, "positive", {
        "TopThree": (0, 1, 2),
        "TopFive": (0, 1, 2, 3, 4),
        "Opposite": (21, 22, 23),
    }),
    Study("unweighted_negative", LINEAR, 0, "negative", {
        "BottomThree": (21, 22, 23),
        "BottomFive": (19, 20, 21, 22, 23),
    }),
    Study("weighted_signed_tied_ranks", TIED, 1, "standard", {
        "PositiveWeighted": (0, 1, 3, 5),
        "NegativeWeighted": (18, 21, 22, 23),
        "DiscreteTieA": (0, 1, 2, 4),
        "DiscreteTieB": (0, 1, 3, 10),
        "ZeroHitWeights": (10, 11, 12, 13),
    }),
    Study("quadratic_weight_negative", TIED, 2, "negative", {
        "NegativeWeighted": (17, 21, 22, 23),
        "ExtremeWeighted": (7, 21, 22, 23),
        "BottomFour": (20, 21, 22, 23),
    }),
    Study("square_root_weight_positive",
          (81,) * 2 + (36,) * 3 + (16,) * 2 + (4,) * 3 + (0,) * 3 + (-1,) * 3
          + (-9,) * 3 + (-25,) * 3 + (-100,) * 2, 0.5, "positive", {
              "TopThree": (0, 1, 2),
              "SquareRootWeighted": (0, 1, 3, 7),
          }),
    Study("deep_rare_tail", tuple(range(14, -13, -1)), 0, "positive", {
        "TopSix": (0, 1, 2, 3, 4, 5),
    }),
)


def walk(weights, hits, direction):
    """Full rank walk using common integer units for all steps in one set."""
    hit_weights = sum(weights[index] for index in hits)
    zero_fallback = hit_weights == 0
    members = len(hits)
    misses = len(weights) - members
    denominator = misses * (members if zero_fallback else hit_weights)
    hit_at = iter(hits)
    next_hit = next(hit_at, -1)
    running = high = low = 0
    for index, weight in enumerate(weights):
        if index == next_hit:
            running += misses * (1 if zero_fallback else weight)
            next_hit = next(hit_at, -1)
        else:
            running -= members if zero_fallback else hit_weights
        high = max(high, running)
        low = min(low, running)
    assert running == 0
    if direction == "positive":
        score = high
    elif direction == "negative":
        score = low
    elif high == -low:
        score = 0
    else:
        score = high if high > -low else low
    return score, denominator, zero_fallback


def exact_tails(study):
    if study.weight == 0.5:
        weights = [math.isqrt(abs(rank)) for rank in study.ranks]
        assert all(weight * weight == abs(rank) for rank, weight in zip(study.ranks, weights))
    else:
        weights = [abs(rank) ** study.weight for rank in study.ranks]
    observed = {
        name: walk(weights, hits, study.direction) for name, hits in study.sets.items()
    }
    theory = {}
    for size in sorted({len(hits) for hits in study.sets.values()}):
        counts = Counter(
            Fraction(score, denominator)
            for hits in combinations(range(len(weights)), size)
            for score, denominator, _ in (walk(weights, hits, study.direction),)
        )
        assert sum(counts.values()) == math.comb(len(weights), size)
        for name, hits in study.sets.items():
            if len(hits) != size:
                continue
            numerator, denominator, fallback = observed[name]
            magnitude = Fraction(abs(numerator), denominator)
            sign = -1 if study.direction == "negative" or numerator < 0 else 1
            defined = study.direction != "standard" or numerator != 0
            eligible = {
                sign * score: count
                for score, count in counts.items()
                if study.direction != "standard" or sign * score > 0
            }
            total = sum(eligible.values()) if defined else 0
            extreme = sum(count for score, count in eligible.items() if score >= magnitude) if defined else 0
            mean_abs = sum(abs(score) * count for score, count in eligible.items()) / total if total else None
            theory[name] = {
                "set_size": size,
                "exact_score": float(Fraction(numerator, denominator)),
                "exact_tail": float(Fraction(extreme, total)) if total else None,
                "null_extremes": extreme,
                "null_conditioning_count": total,
                "distinct_null_scores": len(counts),
                "possible_subsets": sum(counts.values()),
                "exact_normalization_mean": float(mean_abs) if mean_abs is not None else None,
                "hit_weight_fallback": fallback,
            }
    return theory


def prepare(binary, directory, study):
    directory.mkdir()
    db, universe, ranking, sets = [
        directory / name for name in ("calibration.kenrich", "universe.txt", "scores.rnk", "sets.gmt")
    ]
    ids = [f"g{index:04}" for index in range(len(study.ranks))]
    universe.write_text("".join(f"{gene}\n" for gene in ids), encoding="utf-8")
    # Write reversed input to exercise deterministic tie ordering by identifier.
    ranking.write_text(
        "".join(f"{gene}\t{score}\n" for gene, score in reversed(list(zip(ids, study.ranks)))),
        encoding="utf-8",
    )
    sets.write_text(
        "".join("\t".join([name, "Synthetic calibration set", *(ids[index] for index in hits)]) + "\n"
                for name, hits in study.sets.items()),
        encoding="utf-8",
    )
    run(binary, "db", "build", "--species", "Synthetic calibration", "--taxonomy-id", "9606",
        "--resource-release", "multilevel-calibration-v1", "--gmt", sets, "--genes", universe,
        "--output", db)
    return ["--db", db, "--ranking", ranking, "--universe", universe, "--min-size", "1",
            "--weight", str(study.weight), "--score", study.direction, "--adjust", "none"]


def finite(row, key):
    value = row[key]
    assert value is None or math.isfinite(value), (row["id"], key, value)
    return value


def validate_row(study, reference, row):
    assert math.isclose(row["es"], reference["exact_score"], rel_tol=0, abs_tol=1e-12), (study.name, row)
    assert row["tied_adjacent_ranks"] == len(study.ranks) - len(set(study.ranks)), (study.name, row)
    assert row["zero_weight_fallback"] == reference["hit_weight_fallback"], (study.name, row)
    for column in ("nes", "p_value", "log_p_value", "log_monte_carlo_se", "monte_carlo_se"):
        finite(row, column)
    probability = row["p_value"]
    if probability is not None:
        assert 0 < probability <= 1 and math.isclose(math.log(probability), row["log_p_value"]), row
    if reference["exact_tail"] is None:
        assert row["status"] == "no_score_direction" and probability is None, row
    if row["status"] == "multilevel":
        assert probability is not None and 0 < row["log_monte_carlo_se"] <= 0.5, row
        assert row["evaluations"] > 0, row
    elif row["status"] not in ("simple", "permutation_resolution_limit"):
        assert probability is None, row


def wilson(successes, count):
    if count == 0:
        return None
    z = 1.959963984540054
    rate = successes / count
    scale = 1 + z * z / count
    center = (rate + z * z / (2 * count)) / scale
    radius = z * math.sqrt(rate * (1 - rate) / count + z * z / (4 * count * count)) / scale
    return [max(0, center - radius), min(1, center + radius)]


def summarize(reference, rows):
    statuses = dict(sorted(Counter(row["status"] for row in rows).items()))
    multi = [row for row in rows if row["status"] == "multilevel"]
    exact = reference["exact_tail"]
    ratio = [row["p_value"] / exact for row in multi]
    log_error = [math.log(value) for value in ratio]
    cover = sum(abs(error) <= 1.959963984540054 * row["log_monte_carlo_se"]
                for error, row in zip(log_error, multi))
    evaluations = [row["evaluations"] for row in rows]
    normalizer = [row["normalization_denominator"] for row in rows if row["normalization_denominator"] is not None]
    return reference | {
        "attempts": len(rows),
        "statuses": statuses,
        "num_estimates": sum(row["p_value"] is not None for row in rows),
        "multilevel_estimates": len(multi),
        "conditional_mean_relative_bias": mean(ratio) - 1 if ratio else None,
        "conditional_relative_bias_mcse": stdev(ratio) / math.sqrt(len(ratio)) if len(ratio) > 1 else None,
        "conditional_rms_log_error": math.sqrt(mean(error * error for error in log_error)) if ratio else None,
        "conditional_factor_two": sum(0.5 <= value <= 2 for value in ratio),
        "conditional_log_normal_95_covered": cover,
        "conditional_log_normal_95_coverage_wilson": wilson(cover, len(multi)),
        "median_reported_log_se": median(row["log_monte_carlo_se"] for row in multi) if multi else None,
        "minimum_evaluations": min(evaluations),
        "maximum_evaluations": max(evaluations),
        "mean_reported_null_normalizer": mean(normalizer) if normalizer else None,
    }


def study_run(binary, directory, study, seeds):
    args = prepare(binary, directory, study)
    theory = exact_tails(study)
    rows_by_term = {name: [] for name in study.sets}
    for seed in seeds:
        actual = run(binary, "gsea-multilevel", *args, "--seed", str(seed), "--permutations", "1000",
                     "--multilevel-particles", "128", "--multilevel-replicates", "8")["results"]
        assert {row["id"] for row in actual} == study.sets.keys() and len(actual) == len(study.sets)
        for row in actual:
            validate_row(study, theory[row["id"]], row)
            rows_by_term[row["id"]].append(row)
    return {
        "ranking_size": len(study.ranks),
        "rank_score_ties": len(study.ranks) - len(set(study.ranks)),
        "weight": study.weight,
        "convention": study.direction,
        "terms": {name: summarize(theory[name], rows) for name, rows in rows_by_term.items()},
    }


def budget_check(binary, directory):
    study = STUDIES[-1]
    args = prepare(binary, directory, study)
    row, = run(binary, "gsea-multilevel", *args, "--seed", "0",
               "--multilevel-max-evaluations", "3")["results"]
    assert row["status"] == "multilevel_budget", row
    assert row["evaluations"] == 3 and row["log_p_value"] is None and row["p_value"] is None, row
    sibling, = run(binary, "gsea-simple", *args, "--seed", "0")["results"]
    assert sibling["status"] == "permutation_resolution_limit" and sibling["evaluations"] == 0
    return {
        "evaluation_budget": 3, "multilevel_status": row["status"],
        "multilevel_evaluations": row["evaluations"], "multilevel_reports_p": row["p_value"] is not None,
        "simple_status": sibling["status"], "simple_reports_p": sibling["p_value"] is not None,
    }


def equal_weighted_tail_check(binary, directory):
    study = Study("equal_weighted_tail", TIED, 1, "standard", {
        "TieA": (0, 1, 3, 21), "TieB": (2, 7, 8, 10),
    })
    args = prepare(binary, directory, study)
    theory = exact_tails(study)
    expected = float(Fraction(1644, 5792))
    assert all(row["exact_score"] == 0.7 and row["exact_tail"] == expected for row in theory.values())
    output = {"mathematical_score": 0.7, "exact_inclusive_tail": expected, "seed": 3}
    for method, permutations in (("simple", 20_000), ("multilevel", 32)):
        rows = run(binary, f"gsea-{method}", *args, "--seed", "3", "--permutations",
                   str(permutations))["results"]
        first, second = rows
        for row in rows:
            validate_row(study, theory[row["id"]], row)
            assert row["status"] == method, row
        assert first["extreme_samples"] == second["extreme_samples"] and first["p_value"] == second["p_value"]
        if method == "simple":
            assert abs(first["p_value"] - expected) < 0.015, first
        else:
            assert second["reused_multilevel_estimate"], second
        output[method] = {
            "permutations": permutations, "display_scores": [row["es"] for row in rows],
            "inclusive_exceedances": first["extreme_samples"], "estimated_p": first["p_value"],
            "reused_estimate": second["reused_multilevel_estimate"],
        }
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seeds", type=int, default=128, help="number of consecutive seeds starting at zero")
    args = parser.parse_args()
    if args.seeds < 2:
        parser.error("--seeds must be at least two")
    binary = args.binary.resolve()
    with TemporaryDirectory(prefix="kira-multilevel-calibration-") as root:
        directory = Path(root)
        output = {
            "algorithm": "standard library exact full rank walks with integer steps and rational score grouping",
            "seed_range_inclusive": [0, args.seeds - 1],
            "initial_permutations": 1000,
            "particles": 128,
            "independent_replicates": 8,
            "proposed_swaps_per_particle": 12,
            "studies": {study.name: study_run(binary, directory / study.name, study, range(args.seeds))
                        for study in STUDIES},
            "budget_control": budget_check(binary, directory / "budget_control"),
            "equal_weighted_tail_control": equal_weighted_tail_check(binary, directory / "weighted_control"),
        }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
