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
import platform
from statistics import mean, median, stdev
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from validate_go_release import run, sha256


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

HOLDOUT_START = 100_000
FIXED_PILOT = 4_294_000_019
NORMAL_95 = 1.959963984540054
HOLDOUT_STUDY = Study(
    "positive_skew",
    (21, 15, 11, 9, 8, 7, 6, 5, 4, 3, 3, 2, 2, 1, 1, 0, 0, 0, -1),
    2,
    "standard",
    {"Weak": (5, 9, 12, 13), "Bottom": (15, 16, 17, 18), "Top": (0, 1, 2, 3)},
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


def check_binomial_bounds(probability, count, row):
    """Check endpoints using absolute binomial masses, independent of Rust's relative sums."""
    hits = round(probability * count)
    assert math.isclose(hits / count, probability, abs_tol=1e-15, rel_tol=0)
    u = row["diagnostic_uniform"]
    assert 0 < u < 1
    # Find the reporting boundary directly from the relative SE criterion.
    first = next(k for k in range(1, count + 1) if math.sqrt((1 - k / count) / k) <= .5)
    assert first <= hits
    for column, tail in (("diagnostic_log_lower", .025), ("diagnostic_log_upper", .975)):
        p = math.exp(row[column])
        if hits == first and column == "diagnostic_log_lower" and u <= .975:
            assert p == math.nextafter(0., 1.)
            continue
        if p == 1:
            assert hits == count and column == "diagnostic_log_upper"
            continue
        def mass(i):
            return math.exp(math.log(math.comb(count, i)) + i * math.log(p)
                            + (count - i) * math.log1p(-p))
        kept = 1 - math.fsum(mass(i) for i in range(first))
        at = mass(hits)
        above = []
        term = at
        for i in range(hits, count):
            term *= (count - i) * p / ((i + 1) * (1 - p))
            above.append(term)
        upper_mass = math.fsum(above)
        if kept < .5:
            kept = upper_mass + math.fsum(mass(i) for i in range(first, hits + 1))
        survival = (upper_mass + (1 - u) * at) / kept
        if hits == count and u >= .975:
            assert column == "diagnostic_log_lower" and p == math.nextafter(1., 0.)
        elif math.isclose(p, probability, abs_tol=1e-15, rel_tol=0):
            if column == "diagnostic_log_upper":
                assert survival >= tail - 1e-12
            else:
                assert survival <= tail + 1e-12
        else:
            assert math.isclose(survival, tail, abs_tol=1e-12, rel_tol=0), (row, survival)


def cosine_rule(order):
    """Clenshaw-Curtis weights on [0,1], computed from cosine moments."""
    for j in range(order + 1):
        theta = math.pi * j / order
        weight = 1 - math.fsum(
            (1 if 2 * k == order else 2) * math.cos(2 * k * theta) / (4 * k * k - 1)
            for k in range(1, order // 2 + 1)
        )
        yield (1 + math.cos(theta)) / 2, weight / (order * (2 if j in (0, order) else 1))


COSINE_RULE = tuple(cosine_rule(64))
FINE_RULE = tuple(cosine_rule(256))


def conditional_probability(n, variance, shift):
    """Independent angle integration from the positive diagonal."""
    z = math.sqrt(n) * shift
    length = math.hypot(z, math.sqrt((n - 1) * variance))
    if n == 3:
        gap = 2 * variance / (length + z) if z > 0 else length - z
        return 1 - math.expm1(-math.sqrt(n) * gap / 2) / math.expm1(-math.sqrt(n) * length)
    angle = math.atan2(math.sqrt((n - 1) * variance), -z)
    tilt = math.sqrt(n) * length / 2
    rule = FINE_RULE if n > 16 or tilt > 40 else COSINE_RULE

    def integrate(start, stop):
        width = stop - start
        return width * math.fsum(
            weight * math.sin(x)**(n - 2) * math.exp(-tilt * (1 + math.cos(x)))
            for t, weight in rule for x in (start + t * width,)
        )

    a = integrate(0, angle)
    return a / (a + integrate(angle, math.pi))


def skew_adjusted(row):
    if "replicate_log_moments" in row:
        return row.get("product_skew_adjusted", False)
    return row["diagnostic_interval_method"] == "replicate_skew_adjusted_lognormal"


def check_conditional_bounds(row, n, avg, variance, *, legacy=False):
    """Require the exact model quantile within 1e-12 of each unclipped endpoint."""
    estimate = row["log_p_value"]
    quadratic = constant = 0.
    if row.get("levels") and not row["edge_strata"] and not legacy:
        stages = row["levels"] + 1
        survival = math.exp(avg / stages)
        k = (2 - survival) / (stages * (1 - survival))
        a = k * (2 * n - 1) / (6 * (n - 1))
        expected = conditional_probability(n, variance, .5 / a) > .975
        assert skew_adjusted(row) == expected, row
        if expected:
            quadratic, constant = a, k * variance / (6 * n)
    elif "levels" in row:
        assert not skew_adjusted(row)

    def probability(end):
        # Invert the increasing quadratic branch before integrating.
        y = end - avg + constant
        disc = 1 - 4 * quadratic * y
        if disc <= 0:
            return 1.
        return conditional_probability(n, variance, 2 * y / (1 + math.sqrt(disc)))

    for column, tail in (("diagnostic_log_lower", .025), ("diagnostic_log_upper", .975)):
        end = row[column]
        if column == "diagnostic_log_upper" and estimate == 0:
            assert end == 0
            continue
        left = probability(end - 1e-12)
        right = probability(end + 1e-12)
        if column == "diagnostic_log_lower" and end == estimate:
            assert left <= tail, row
        elif column == "diagnostic_log_upper" and end == 0:
            assert left <= tail, row
        elif column == "diagnostic_log_upper" and end == estimate:
            assert right >= tail, row
        else:
            assert left <= tail <= right, (row, left, tail, right)


def log_moments(row):
    if "replicate_log_moments" in row:
        assert row["conditional_lognormal"]
        return row["replicate_log_moments"]
    assert row["diagnostic_interval_method"] in ("replicate_conditional_lognormal",
                                                  "replicate_skew_adjusted_lognormal")
    return row["replicate_log_mean"], row["replicate_log_variance"]


def previous_interval(row, n):
    """Paired modified Cox reference on exactly the same replicate summaries."""
    if not row["levels"] or row["multilevel_replicates_nonzero"] != n:
        return row["diagnostic_log_lower"], row["diagnostic_log_upper"]
    avg, variance = log_moments(row)
    center = avg + variance / 2
    radius = t_critical_95(n) * math.hypot(math.sqrt(variance / n),
                                         variance / math.sqrt(2 * (n - 1)))
    return min(center - radius, row["log_p_value"]), min(0, max(center + radius, row["log_p_value"]))


def validate_row(study, reference, row, *, legacy=False):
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
    if reference["exact_score"] == 0 and study.direction != "standard":
        assert probability == 1 and row["extreme_samples"] == row["tail_samples"], row
    if row["status"] == "multilevel":
        assert probability is not None and 0 <= row["log_monte_carlo_se"] <= 0.5, row
        assert row["levels"] == 0 or row["log_monte_carlo_se"] > 0, row
        lo, hi = row["diagnostic_log_lower"], row["diagnostic_log_upper"]
        assert lo <= row["log_p_value"] <= hi <= 0 and lo < hi, row
        if row["levels"] == 0:
            assert row["uncertainty_reliability"] == "binomial_diagnostic"
            count = 128 * row["multilevel_replicates_completed"]
            check_binomial_bounds(probability, count, row)
        elif row["multilevel_replicates_nonzero"] == row["multilevel_replicates_completed"]:
            n = row["multilevel_replicates_completed"]
            avg, variance = log_moments(row)
            assert variance > 0 and avg <= row["log_p_value"] + 1e-12
            check_conditional_bounds(row, n, avg, variance, legacy=legacy)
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


def adaptive_rows(binary, args, study, theory, seeds, *, legacy=False):
    rows_by_term = {name: [] for name in study.sets}
    for seed in seeds:
        actual = run(binary, "gsea-multilevel", *args, "--seed", str(seed), "--permutations", "1000",
                     "--multilevel-particles", "128", "--multilevel-replicates", "8")["results"]
        assert {row["id"] for row in actual} == study.sets.keys() and len(actual) == len(study.sets)
        for row in actual:
            validate_row(study, theory[row["id"]], row, legacy=legacy)
            rows_by_term[row["id"]].append(row)
    return rows_by_term


def study_run(binary, directory, study, seeds):
    args = prepare(binary, directory, study)
    theory = exact_tails(study)
    rows_by_term = adaptive_rows(binary, args, study, theory, seeds)
    return {
        "ranking_size": len(study.ranks),
        "rank_score_ties": len(study.ranks) - len(set(study.ranks)),
        "weight": study.weight,
        "convention": study.direction,
        "terms": {name: summarize(theory[name], rows) for name, rows in rows_by_term.items()},
    }


def t_critical_95(replicates):
    """Student t 0.975 quantiles for the two predeclared replicate counts."""
    return {8: 2.3646242515927844, 16: 2.131449545559323}[replicates]


def intervals(log_p, log_se, count):
    """Return log bounds, encoding a probability-scale lower bound of zero as -inf."""
    t95 = t_critical_95(count)
    l_ratio, u_ratio = 1 - t95 * log_se, 1 + t95 * log_se
    return {
        "normal_log": (log_p - NORMAL_95 * log_se, min(0, log_p + NORMAL_95 * log_se)),
        "student_t_log": (log_p - t95 * log_se, min(0, log_p + t95 * log_se)),
        "student_t_probability": (
            log_p + math.log(l_ratio) if l_ratio > 0 else -math.inf,
            min(0, log_p + math.log(u_ratio)),
        ),
    }


def coverage_metrics(reference, rows, replicates):
    exact = reference["exact_tail"]
    possible = exact is not None
    resolved = [row for row in rows if row["log_p_value"] is not None]
    routed = [row for row in rows if row["inference_route"] == "multilevel"]
    split = [row for row in routed if row["log_p_value"] is not None]
    report = {
        "attempts": len(rows),
        "deterministic_one_sided_boundary": exact == 1 and reference["exact_score"] == 0,
        "score_direction_available": possible,
        "resolved": len(resolved),
        "resolution_rate": len(resolved) / len(rows),
        "resolution_rate_wilson": wilson(len(resolved), len(rows)),
        "multilevel_routed": len(routed),
        "multilevel_resolved": len(split),
        "conditional_multilevel_resolution_rate": len(split) / len(routed) if routed else None,
        "conditional_multilevel_resolution_rate_wilson": wilson(len(split), len(routed)),
        "computation_outcomes": dict(Counter(row["computation_outcome"] for row in rows)),
        "evaluations": {
            "mean": mean(row["evaluations"] for row in rows),
            "min": min(row["evaluations"] for row in rows),
            "max": max(row["evaluations"] for row in rows),
        },
        "pilot_levels": dict(Counter(row["levels"] for row in routed)),
        "multilevel_nonzero_replicates": dict(Counter(row["multilevel_replicates_nonzero"] for row in routed)),
    }
    if not possible:
        return report
    truth = math.log(exact)
    for name, cases in (("resolved", resolved), ("multilevel", split)):
        errors = [row["log_p_value"] - truth for row in cases]
        rel = [math.expm1(error) for error in errors]
        report[f"{name}_quality"] = {
            "relative_bias": mean(rel) if rel else None,
            "relative_bias_mcse": stdev(rel) / len(rel)**0.5 if len(rel) > 1 else None,
            "relative_rmse": mean(error**2 for error in rel)**0.5 if rel else None,
            "log_rmse": mean(error**2 for error in errors)**0.5 if errors else None,
        }
    candidates = {}
    for row in split:
        bounds = intervals(row["log_p_value"], row["log_monte_carlo_se"], replicates)
        bounds["previous_route_specific"] = previous_interval(row, replicates)
        bounds["route_specific"] = (row["diagnostic_log_lower"], row["diagnostic_log_upper"])
        for method, (lo, hi) in bounds.items():
            counts = candidates.setdefault(method, {"covered": 0, "probability_widths": [], "log_widths": []})
            counts["covered"] += lo <= truth <= hi
            counts["probability_widths"].append(math.exp(hi) - math.exp(lo))
            counts["log_widths"].append(hi - lo)
    report["intervals"] = {}
    for method, evidence in candidates.items():
        coverage = evidence["covered"] / len(split)
        percentiles = wilson(evidence["covered"], len(split))
        prob_width = median(evidence["probability_widths"])
        log_width = median(evidence["log_widths"])
        report["intervals"][method] = {
            "covered": evidence["covered"],
            "coverage": coverage,
            "coverage_wilson": percentiles,
            "covered_per_attempt": evidence["covered"] / len(rows),
            "median_probability_width": prob_width,
            "median_log_width": log_width if math.isfinite(log_width) else None,
            "unbounded_log_width_count": sum(not math.isfinite(width) for width in evidence["log_widths"]),
            "holds_preregistered_coverage_criterion": (
                .90 <= coverage <= .99 and percentiles[0] <= .95 <= percentiles[1]
                if len(split) >= 100 else None
            ),
        }
    return report


def diagnostic_rows(binary, args, study, theory, start, count, replicates, fixed):
    db, ranks = args[1], args[3]
    command = [
        binary, "--db", db, "--ranking", ranks, "--weight", str(study.weight), "--score", study.direction,
        "--start-seed", str(start), "--seeds", str(count), "--replicates", str(replicates),
    ]
    if fixed is not None:
        command.extend(["--fixed-pilot-seed", str(fixed)])
    response = subprocess.run(command, text=True, capture_output=True, check=True, timeout=3600)
    observed = {name: [] for name in study.sets}
    for line in response.stdout.splitlines():
        rows = json.loads(line)
        assert len(rows) == len(study.sets) and {row["id"] for row in rows} == study.sets.keys()
        for row in rows:
            validate_row(study, theory[row["id"]], row)
            if theory[row["id"]]["exact_tail"] is not None:
                if theory[row["id"]]["exact_score"] == 0 and study.direction != "standard":
                    assert row["p_value"] == 1 and row["extreme_samples"] == row["tail_samples"]
                else:
                    assert row["inference_route"] == "multilevel", row
            observed[row["id"]].append(row)
    assert {len(rows) for rows in observed.values()} == {count}
    return observed


def holdout_run(binary, diagnostic, root, count, full, first_seed):
    experiments = dict()
    began = perf_counter()
    for study in (*STUDIES, HOLDOUT_STUDY):
        args = prepare(binary, root / study.name, study)
        theory = exact_tails(study)
        experiments[study.name] = {"oracle": theory, "routes": {}}
        routes = experiments[study.name]["routes"]
        start = perf_counter()
        adaptive = adaptive_rows(binary, args, study, theory, range(first_seed, first_seed + count))
        routes["adaptive"] = {
            "seconds": perf_counter() - start,
            "terms": {name: coverage_metrics(theory[name], rows, 8) for name, rows in adaptive.items()},
        }
        for mode, replicates, fixed in (
            ("isolated_varying_pilot", 8, None),
            ("isolated_fixed_pilot", 8, FIXED_PILOT),
            ("isolated_more_replicates", 16, None),
        ):
            start = perf_counter()
            observed = diagnostic_rows(diagnostic, args, study, theory, first_seed, count, replicates, fixed)
            routes[mode] = {
                "seconds": perf_counter() - start,
                "terms": {name: coverage_metrics(theory[name], rows, replicates) for name, rows in observed.items()},
            }
    return {
        "suite": "full" if full else "smoke",
        "binary_sha256": sha256(binary),
        "diagnostic_binary_sha256": sha256(diagnostic),
        "tool_version": subprocess.check_output([binary, "--version"], text=True).strip(),
        "platform": platform.platform(),
        "recorded_baseline_sha256": sha256(Path(__file__).resolve().parents[1] / "benchmarks/gsea-multilevel-calibration.json"),
        "seed_range_inclusive": [first_seed, first_seed + count - 1],
        "fixed_pilot_seed": FIXED_PILOT,
        "coverage_criterion": (
            "Conditional intervals should cover 90% to 99%, with the Wilson interval including 95%, "
            "in every term and route with at least 100 resolved multilevel estimates. "
            "Terms sharing estimates are not pooled."
        ),
        "scientific_status": "experimental_diagnostics",
        "wall_seconds": perf_counter() - began,
        "studies": experiments,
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
    parser.add_argument("--seeds", type=int, help="number of consecutive seeds in the selected suite")
    parser.add_argument("--suite", choices=("baseline", "smoke", "full"), default="baseline")
    parser.add_argument("--holdout-start", type=int, default=HOLDOUT_START)
    parser.add_argument("--require-coverage", action="store_true",
                        help="Exit nonzero on any missed route-specific criterion")
    parser.add_argument("--diagnostic-binary", type=Path, help="built gsea_multilevel_diagnostic example")
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    if args.seeds is None:
        args.seeds = 8 if args.suite == "smoke" else 128
    if not 2 <= args.seeds < HOLDOUT_START:
        parser.error(f"--seeds must be in [2, {HOLDOUT_START})")
    if args.require_coverage and (args.suite != "full" or args.seeds < 128):
        parser.error("coverage enforcement requires the full suite with at least 128 seeds")
    if args.holdout_start < HOLDOUT_START:
        parser.error("holdout seeds must be disjoint from the baseline")
    binary = args.binary.resolve()
    with TemporaryDirectory(prefix="kira-multilevel-calibration-") as root:
        directory = Path(root)
        if args.suite != "baseline":
            if args.diagnostic_binary is None:
                parser.error("--diagnostic-binary is required for holdout runs")
            output = holdout_run(binary, args.diagnostic_binary.resolve(), directory, args.seeds, args.suite == "full", args.holdout_start)
            output["budget_control"] = budget_check(binary, directory / "budget_control")
            output["equal_weighted_tail_control"] = equal_weighted_tail_check(binary, directory / "weighted_control")
            # A previously eligible comparison cannot disappear by losing
            # resolution or by moving the difficult thresholds to another route.
            prior = Path(__file__).resolve().parents[1] / "benchmarks/gsea-multilevel-holdout.json"
            required = {
                (study, route, name)
                for study, experiment in json.loads(prior.read_text())["studies"].items()
                for route, values in experiment["routes"].items()
                for name, term in values["terms"].items()
                if term["multilevel_resolved"] >= 100
            }
            # The original archive contains only 75 eligible settings.
            # Later studies added three more. Losing any of them is a failure.
            extended = prior.with_name("gsea-stratified.json")
            required.update((term["study"], route, term["term"])
                            for run_data in json.loads(extended.read_text())["holdouts"]
                            for route, rows in run_data["routes"].items()
                            for term in rows if term["multilevel_resolved"] >= 100)
            tested, missed = [], []
            for study, experiment in output["studies"].items():
                for route, values in experiment["routes"].items():
                    for name, summary in values["terms"].items():
                        condition = summary.get("intervals", {}).get("route_specific", {}).get(
                            "holds_preregistered_coverage_criterion")
                        if condition is not None:
                            tested.append([study, route, name])
                            if not condition:
                                missed.append(tested[-1])
            missing = sorted(required.difference(map(tuple, tested)))
            output["route_specific_gate"] = {"tested": len(tested), "failed": missed,
                                             "missing_prior_checks": missing,
                                             "prior_holdout_sha256": sha256(prior),
                                             "extended_holdout_sha256": sha256(extended)}
            print(json.dumps(output, indent=2, sort_keys=True, allow_nan=False))
            if args.require_coverage and (not tested or missed or missing):
                raise SystemExit(1)
            return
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
