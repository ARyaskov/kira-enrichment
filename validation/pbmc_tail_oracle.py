#!/usr/bin/env python3
"""Independently count and sample the audited size-three PBMC3k GSEA tails."""

import argparse
from bisect import bisect_right
from decimal import Decimal
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import platform
from random import Random

import numpy as np


CASES = (
    ("c000001", "Naive_CD4_T_cells", "negative"),
    ("c000002", "CD8_T_cells", "positive"),
    ("c000009", "Naive_CD4_T_cells", "positive"),
)
TOLERANCE = 32 * np.finfo(np.float64).eps


def dense_extrema(weights, hits):
    """Independent rational walk used for the observed score and small controls."""
    size = len(hits)
    total = sum(weights[x] for x in hits)
    steps = {x: Fraction(weights[x], total) if total else Fraction(1, size) for x in hits}
    miss = Fraction(-1, len(weights) - size)
    value = high = low = Fraction(0)
    for i in range(len(weights)):
        value += steps.get(i, miss)
        high = max(high, value)
        low = min(low, value)
    return high, low


def pairs_at_most(ascending, bound):
    """Count unordered pairs of different positions, including repeated weights."""
    left, right, pairs = 0, len(ascending) - 1, 0
    while left < right:
        if ascending[left] + ascending[right] <= bound:
            pairs += right - left
            left += 1
        else:
            right -= 1
    return pairs


def floor_product(coefficient, value):
    return coefficient.numerator * value // coefficient.denominator


def count_extreme_triples(weights, threshold):
    """Count subsets with positive ES >= threshold using integer inequalities.

    A peak above one half dominates the negative excursion because the span
    of a full walk is at most one. At a hit with zero-based index i and j
    earlier hits, the peak can qualify only if i - j <= (1 - threshold) * M,
    where M is the number of misses. A qualifying triple has at least one
    hit in that prefix. Partitioning by its number of prefix hits makes
    the three counts disjoint.
    """
    n = len(weights)
    if n <= 3 or not Fraction(1, 2) < threshold <= 1 or min(weights) < 0:
        raise ValueError("need nonnegative weights, at least four ranks, and threshold in (1/2, 1]")
    misses = n - 3
    bound = (1 - threshold) * misses
    prefix_size = min(n, math.floor(bound) + 3)
    early = weights[:prefix_size]
    suffix = sorted(weights[prefix_size:])
    smallest_suffix = suffix[0] if suffix else 0
    zeros = bisect_right(suffix, 0)
    first, second = [], []
    for i in range(prefix_size):
        needed = threshold + Fraction(i, misses)
        first.append((1 - needed) / needed)
        needed = threshold + Fraction(i - 1, misses)
        second.append((1 - needed) / needed if i else Fraction(0))
    first_limits = [floor_product(coefficient, weight) for coefficient, weight in zip(first, early)]
    one_early = 0
    if len(suffix) >= 2:
        min_pair = suffix[0] + suffix[1]
        for weight, limit in zip(early, first_limits):
            if weight and limit >= min_pair:
                one_early += pairs_at_most(suffix, limit)
    two_early = 0
    if suffix:
        for j in range(1, prefix_size):
            later = early[j]
            second_limit = second[j]
            for i in range(j):
                earlier = early[i]
                pair_weight = earlier + later
                if pair_weight == 0:
                    # Only an entirely zero-weight triple invokes the uniform walk.
                    if threshold + Fraction(j - 1, misses) <= Fraction(2, 3):
                        two_early += zeros
                    continue
                # Either of the first two hits can cross the same threshold.
                limit = max(first_limits[i] - later, floor_product(second_limit, pair_weight))
                if limit >= smallest_suffix:
                    two_early += bisect_right(suffix, limit)
    # With three prefix hits the last hit alone reaches the threshold.
    three_early = math.comb(prefix_size, 3)
    by_prefix_hits = [one_early, two_early, three_early]
    return {
        "prefix_ranks": prefix_size,
        "extreme_triples": sum(by_prefix_hits),
        "extreme_triples_by_prefix_hits": by_prefix_hits,
        "all_triples": math.comb(n, 3),
    }


def verify_exact_counter():
    rng = Random(70403)
    tested = 0
    triple_checks = 0
    inputs = [
        [0, 0, 0, 0],
        [0, 0, 0, 2, 0, 1, 1],
        [1, 2, 3, 4, 5, 6],
        [0, 99, 0, 0, 0, 10, 0],
    ]
    inputs += [[rng.randrange(8) for _ in range(n)] for n in range(4, 14) for _ in range(5)]
    for weights in inputs:
        for ordered in (weights, weights[::-1]):
            dense = [(hits, *dense_extrema(ordered, hits)) for hits in combinations(range(len(ordered)), 3)]
            thresholds = {Fraction(3, 5), Fraction(2, 3), Fraction(3, 4), Fraction(1)}
            thresholds.update(high for _, high, _ in dense[::37] if high > Fraction(1, 2))
            for threshold in sorted(thresholds):
                counted = count_extreme_triples(ordered, threshold)
                prefix = counted["prefix_ranks"]
                expected = [0, 0, 0, 0]
                for hits, high, low in dense:
                    if high >= threshold and high > -low:
                        expected[sum(x < prefix for x in hits)] += 1
                if expected != [0] + counted["extreme_triples_by_prefix_hits"]:
                    raise AssertionError(f"exact counter mismatch: weights={ordered}, threshold={threshold}")
                tested += 1
                triple_checks += len(dense)
    return {
        "status": "pass",
        "method": "independent full rational walk over all triples, checking each prefix count",
        "threshold_cases": tested,
        "brute_force_triple_checks": triple_checks,
    }


def wilson95(hits, draws):
    if draws <= 0:
        raise ValueError("conditional estimation requires eligible draws")
    z = 1.959963984540054
    estimate = hits / draws
    denominator = 1 + z * z / draws
    center = (estimate + z * z / (2 * draws)) / denominator
    half = z * math.sqrt(estimate * (1 - estimate) / draws + z * z / (4 * draws**2)) / denominator
    return [max(0, center - half), min(1, center + half)]


def sampled_extrema(weights, ranks):
    """Score vectorized triples without using the exact counter's inequalities."""
    selected = weights[ranks]
    selected[np.sum(selected, axis=1) == 0] = 1
    after = np.cumsum(selected, axis=1)
    after /= after[:, -1:]
    missed = (ranks - np.arange(3)) / (len(weights) - 3)
    high = np.max(after - missed, axis=1)
    low = np.min(np.column_stack((np.zeros(len(ranks)), after[:, :-1])) - missed, axis=1)
    return high, low


def sample_null(weight_models, draws, seed):
    """Uniform iid tuples conditioned on distinct positions give uniform triples."""
    n = len(weight_models[0][0])
    rng = np.random.Generator(np.random.PCG64DXSM(seed))
    counts = [[0, 0, 0] for _ in weight_models]
    taken = 0
    while taken < draws:
        ranks = np.sort(rng.integers(n, size=(65536, 3)), axis=1)
        ranks = ranks[np.all(np.diff(ranks, axis=1) > 0, axis=1)][:draws - taken]
        taken += len(ranks)
        for (weights, target), count in zip(weight_models, counts):
            high, low = sampled_extrema(weights, ranks)
            count[0] += int(np.count_nonzero(high + low > TOLERANCE))
            count[1] += int(np.count_nonzero(np.abs(high + low) <= TOLERANCE))
            count[2] += int(np.count_nonzero(high >= target - TOLERANCE))
    return counts


def sample_extreme_strata(weight_models, exact, draws, seed):
    """Cross-check rare numerators using samples conditioned on their prefix hits."""
    n = len(weight_models[0][0])
    prefixes = {model["prefix_ranks"] for model in exact}
    if len(prefixes) != 1:
        raise ValueError("stratified cross-check requires a shared cutoff rank")
    prefix = next(iter(prefixes))
    checks = [[] for _ in exact]
    for early in (1, 2):
        rng = np.random.Generator(np.random.PCG64DXSM([*seed, 100 + early]))
        count = [0] * len(exact)
        taken = 0
        while taken < draws:
            first = np.sort(rng.integers(prefix, size=(65536, early)), axis=1)
            last = np.sort(rng.integers(prefix, n, size=(65536, 3 - early)), axis=1)
            unique = np.all(np.diff(first, axis=1) > 0, axis=1) & np.all(np.diff(last, axis=1) > 0, axis=1)
            ranks = np.column_stack((first, last))[unique][:draws - taken]
            taken += len(ranks)
            for i, (weights, threshold) in enumerate(weight_models):
                high, _ = sampled_extrema(weights, ranks)
                count[i] += int(np.count_nonzero(high >= threshold - TOLERANCE))
        population = math.comb(prefix, early) * math.comb(n - prefix, 3 - early)
        for i, model in enumerate(exact):
            hits = model["extreme_triples_by_prefix_hits"][early - 1]
            bounds = wilson95(count[i], draws)
            checks[i].append({
                "prefix_hits": early,
                "stratum_population": population,
                "exact_extreme_fraction": hits / population,
                "draws": draws,
                "extreme": count[i],
                "sampled_extreme_fraction": count[i] / draws,
                "wilson95": bounds,
                "exact_fraction_in_wilson95": bounds[0] <= hits / population <= bounds[1],
            })
    return checks


def integer_weights(scores):
    values = [Fraction(abs(score)) for score in scores]
    scale = math.lcm(*(x.denominator for x in values))
    return [int(x * scale) for x in values]


def fgsea_weights(scores):
    absolute = [float(abs(score)) for score in scores]
    coeff = 2**30 / math.fsum(absolute)
    if coeff >= 1:
        coeff = math.floor(coeff)
    return [round(x * coeff) for x in absolute], coeff


def case_result(reference_root, contrast, term, direction, draws, stratum_draws, seed):
    path = reference_root / f"ref-{contrast}" / "matched_inputs" / "request.json"
    raw = path.read_bytes()
    cfg = json.loads(raw, parse_float=Decimal)["gsea"]
    ranks = cfg["ranking"]
    if cfg["weight"] != 1 or ranks != sorted(ranks, key=lambda row: (-row[1], row[0])):
        raise ValueError(f"{contrast}: expected weight one and descending scores with leading gene-ID tie order")
    if len({gene for gene, _ in ranks}) != len(ranks):
        raise ValueError(f"{contrast}: duplicate rank identifiers")
    if direction == "negative":
        # A negative trough becomes the corresponding positive peak on reversal.
        ranks = ranks[::-1]
    genes = set(cfg["sets"][term])
    hits = tuple(i for i, (gene, _) in enumerate(ranks) if gene in genes)
    if len(hits) != 3:
        raise ValueError(f"{contrast}/{term}: expected three projected hits")
    scores = [score for _, score in ranks]
    integer = integer_weights(scores)
    fgsea, coefficient = fgsea_weights(scores)
    counters, work = [], []
    for weights in (integer, fgsea):
        high, low = dense_extrema(weights, hits)
        if high <= Fraction(1, 2) or high <= -low:
            raise ValueError(f"{contrast}/{term}: expected an excursion above one half in the oriented ranking")
        counters.append({"threshold": high, **count_extreme_triples(weights, high)})
        work.append((np.asarray(weights, dtype=np.float64), float(high)))

    strata = (
        sample_extreme_strata(work, counters, stratum_draws, seed)
        if max(x["prefix_ranks"] for x in counters) <= 64 else [None] * len(counters)
    )
    rows = []
    for model, exact, (positive, zero, extreme), check in zip(
        ("exact_decimal_weights", "fgsea_rescaled_integer_weights"),
        counters,
        sample_null(work, draws, seed),
        strata,
    ):
        threshold = exact.pop("threshold")
        mass = exact["extreme_triples"] / exact["all_triples"]
        sign_draws = positive + (zero if model == "fgsea_rescaled_integer_weights" else 0)
        sign_bounds = wilson95(sign_draws, draws)
        rows.append({
            "weight_model": model,
            "sign_condition": "inclusive" if model == "fgsea_rescaled_integer_weights" else "strict",
            "observed_magnitude": float(threshold),
            "exact_observed_magnitude": str(threshold),
            **exact,
            "unconditional_extreme_probability": mass,
            "denominator_simulation": {
                "draws": draws,
                "positive_draws_after_orientation": positive,
                "balanced_draws": zero,
                "eligible_sign_draws": sign_draws,
                "estimate": sign_draws / draws,
                "wilson95": sign_bounds,
            },
            "exact_numerator_estimate": mass / (sign_draws / draws),
            "exact_numerator_wilson95": [
                mass / sign_bounds[1],
                min(1, mass / sign_bounds[0]) if sign_bounds[0] else 1,
            ],
            "direct_monte_carlo": {
                "extreme_draws": extreme,
                "estimate": extreme / sign_draws,
                "wilson95": wilson95(extreme, sign_draws),
            },
        })
        if check is not None:
            rows[-1]["stratified_extreme_count_cross_check"] = check
    return {
        "contrast": contrast,
        "term": term,
        "original_direction": direction,
        "rank_count": len(ranks),
        "oriented_observed_hit_ranks": [i + 1 for i in hits],
        "reference_request_sha256": hashlib.sha256(raw).hexdigest(),
        "fgsea_weight_scale": coefficient,
        "seed_sequence": seed,
        "models": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reviewed", type=Path, help="PBMC3k run directory with reference request files")
    parser.add_argument("--output", type=Path, help="write JSON evidence to this file")
    parser.add_argument("--draws", type=int, default=2_000_000, help="iid triples per contrast")
    parser.add_argument("--stratum-draws", type=int, default=2_000_000,
                        help="independent triples per rare-tail prefix stratum")
    parser.add_argument("--seed", type=int, default=614207)
    parser.add_argument("--self-test", action="store_true", help="run only the exact small controls")
    args = parser.parse_args()
    if not args.self_test and not args.reviewed:
        parser.error("provide --reviewed for PBMC3k or use --self-test")
    if args.seed < 0 or min(args.draws, args.stratum_draws) < 1:
        parser.error("provide a nonnegative seed and a positive draw count")
    output = {
        "schema": "kira.enrichment.pbmc_tail_oracle/1",
        "platform": f"{platform.system()} {platform.machine()}",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "rng": "PCG64DXSM",
        "exact_counter_checks": verify_exact_counter(),
    }
    if not args.self_test:
        output["results"] = [
            case_result(args.reviewed, contrast, term, direction, args.draws, args.stratum_draws, [args.seed, i])
            for i, (contrast, term, direction) in enumerate(CASES, start=1)
        ]
        output["interpretation"] = (
            "Exact extreme numerator on the fixed ranking and weights. Confidence limits come from "
            "independent binomial simulation of the sign denominator. Direct Monte Carlo also checks "
            "extreme counts at its available resolution. Stratified samples independently check "
            "the rarer numerator when the first possible hit is constrained to a short prefix. "
            "The fgsea model reproduces its weight "
            "rescaling and ideal sign convention on the same canonical ordering."
        )
    rendered = json.dumps(output, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
