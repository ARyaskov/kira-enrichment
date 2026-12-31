#!/usr/bin/env python3
"""Certify lower bounds for PBMC3k conditional tails without Monte Carlo."""

import argparse
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from math import comb, prod
from pathlib import Path
from random import Random

from pbmc_tail_oracle import (
    count_extreme_triples, dense_extrema, fgsea_weights, integer_weights,
)


def negative_count_lower_bound(weights, k, partitions=128):
    """Count only boxes in which every subset has a strictly negative score.

    Leave repeated-block subsets unclassified. For each distinct-block box,
    bound cumulative fractions from above by using maximum weights on the
    left and minimum weights on the right. Earliest ranks minimize the miss
    penalty. All divisions round outwards. A zero denominator gets the
    trivial bound one, also valid for the all-zero uniform fallback.
    """
    n = len(weights)
    width = (n + partitions - 1) // partitions
    ranges = []
    for start in range(0, n, width):
        values = weights[start:start + width]
        ranges.append((start, len(values), min(values), max(values)))
    scale = 1 << 42
    negative = 0
    for box in combinations(ranges, k):
        prefix = cumulative = peak = trough = 0
        remaining = sum(item[2] for item in box)
        for j, (start, _, smallest, largest) in enumerate(box):
            penalty = scale * (start - j) // (n - k)
            trough = min(trough, cumulative - penalty)
            prefix += largest
            remaining -= smallest
            total = prefix + remaining
            cumulative = (scale * prefix + total - 1) // total if total else scale
            peak = max(peak, cumulative - penalty)
        if peak + trough < -1:
            negative += prod(item[1] for item in box)
    return negative


def triple_sign_bound(scores, weights, width=5):
    """Count certified negatives with one exact rank and two blocked ranks.

    Split at zero. If the last rank is nonpositive, vary that rank.
    Otherwise vary the first (positive) rank. In either case, increasing
    the free rank decreases all cumulative hit fractions and increases
    the miss penalty at that hit. Binary search finds a negative suffix.
    Omit subsets sharing a block between the two fixed hits.
    """
    import numpy as np

    n = len(scores)
    zero = sum(x > 0 for x in scores)
    assert all(a >= b for a, b in zip(scores, scores[1:]))
    assert all(a >= b for a, b in zip(weights, weights[1:zero]))
    assert all(a <= b for a, b in zip(weights[zero:], weights[zero + 1:]))
    scale = 1 << 29
    # Max product is 3 * scale squared, safely inside signed 64-bit range.
    top = max(1, max(weights))
    small = np.array([x * scale // top for x in weights], dtype=np.int64)
    large = np.array([(x * scale + top - 1) // top for x in weights], dtype=np.int64)
    blocks = [(start, min(stop, start + width))
              for low, stop in ((0, zero), (zero, n)) for start in range(low, stop, width)]
    start = np.array([a for a, b in blocks])
    end = np.array([b for a, b in blocks])
    high = np.maximum(large[start], large[end - 1])
    low = np.minimum(small[start], small[end - 1])

    def upper(a, b):
        total = a + b
        return np.where(total == 0, scale, (a * scale + total - 1) // np.maximum(total, 1))

    def negative(i, j, k, first, second_lo, second_hi, last):
        a = upper(first, second_lo + last)
        b = upper(first + second_hi, last)
        x = i * scale // (n - 3)
        y = (j - 1) * scale // (n - 3)
        z = (k - 2) * scale // (n - 3)
        peak = np.maximum(np.maximum(a - x, b - y), scale - z)
        trough = np.minimum(np.minimum(-x, a - y), b - z)
        return peak + trough < -1

    total = 0
    for vary_first in (False, True):
        count = int(np.count_nonzero(end <= zero)) if vary_first else len(blocks)
        for offset in range(0, count, 32):
            left, right = np.nonzero(np.arange(offset, min(count, offset + 32))[:, None]
                                     < np.arange(count))
            left += offset
            if vary_first:
                lo, hi = np.zeros_like(left), start[left]
            else:
                lo, hi = np.maximum(zero, end[right]), np.full_like(right, n)
            stop = hi.copy()
            while np.any(lo < hi):
                mid = (lo + hi) // 2
                if vary_first:
                    ok = negative(mid, start[left], start[right], large[mid],
                                  low[left], high[left], low[right])
                else:
                    ok = negative(start[left], start[right], mid, high[left],
                                  low[right], high[right], small[np.minimum(mid, n - 1)])
                active = lo < hi
                hi = np.where(active & ok, mid, hi)
                lo = np.where(active & ~ok, mid + 1, lo)
            total += int(np.sum((stop - lo) * (end[left] - start[left]) * (end[right] - start[right])))
    return total


def self_test():
    rng = Random(13259)
    cases = 0
    for k in (2, 3):
        for n in range(6, 14):
            for weights in ([0] * n, list(range(n)), list(range(1, n + 1)), [rng.randrange(4) for _ in range(n)]):
                pairs = [dense_extrema(weights, h) for h in combinations(range(n), k)]
                negative = sum(high < -low for high, low in pairs)
                for bins in (4, n):
                    assert negative_count_lower_bound(weights, k, bins) <= negative
                    cases += 1
                if all(weights):
                    assert negative_count_lower_bound(weights, k, n) == negative
    for n in range(5, 16):
        for split in range(n + 1):
            scores = [split - i for i in range(n)]
            weights = [abs(x)**2 for x in scores]
            signs = [dense_extrema(weights, h) for h in combinations(range(n), 3)]
            exact = sum(hi < -lo for hi, lo in signs)
            assert triple_sign_bound(scores, weights, 1) == exact
            assert triple_sign_bound(scores, weights) <= exact
            cases += 1
    return cases


def certify(root, contrast, term, size):
    path = root / f"ref-{contrast}"
    request = (path / "matched_inputs" / "request.json").read_bytes()
    cfg = json.loads(request, parse_float=Decimal)["gsea"]
    ranking = cfg["ranking"]
    assert cfg["weight"] == 1 and ranking == sorted(ranking, key=lambda x: (-x[1], x[0]))
    hits = tuple(i for i, (gene, _) in enumerate(ranking) if gene in cfg["sets"][term])
    assert len(hits) == size
    comparison = json.loads((path / "comparison.json").read_text())
    assert comparison["strict"]
    matched = comparison["scenario_results"]["matched_inputs"]
    settings = matched["audit"]["gsea"]
    assert settings["native_seed"] == 42 and settings["fgsea_sample_size"] == 101
    assert settings["multilevel_permutations"] == 1000
    test, = (r for r in matched["results"] if r["comparison"] == "fgsea_multilevel")
    rows = [r for r in test["rows"] if r["term"] == term]
    assert [r["seed"] for r in rows] == [104760, 104802, 104878]
    assert all(r["comparable"] and r["resolved"] and r["native_p"] == rows[0]["native_p"]
               and r["reference_p"] > 0 for r in rows)
    upper = min(3 * r["reference_p"] for r in rows)
    lower = max(r["reference_p"] / 3 for r in rows)
    result = dict(contrast=contrast, term=term, request_sha256=sha256(request).hexdigest(),
                  native=rows[0]["native_p"], reference={r["seed"]: r["reference_p"] for r in rows},
                  gate_intersection=[lower, upper], models={})
    scores = [x for _, x in ranking]
    for name, weights in (("decimal", integer_weights(scores)), ("rescaled", fgsea_weights(scores)[0])):
        high, low = dense_extrema(weights, hits)
        assert high > .5 and high > -low
        if size == 3:
            extreme = count_extreme_triples(weights, high)["extreme_triples"]
        else:
            # ES=1 requires the first two ranks or all hit mass at rank one.
            assert hits == (0, 1) and weights[0] > 0 and high == 1
            extreme = 1 + weights[2:].count(0)
        population = comb(len(ranking), size)
        negative = negative_count_lower_bound(weights, size)
        if size == 3 and extreme / (population - negative) <= upper:
            negative = max(negative, triple_sign_bound(scores, weights))
        maximum = population - negative
        minimum_p = extreme / maximum
        result["models"][name] = dict(population=population, exact_extreme=extreme,
                                      negative_lower_bound=negative, eligible_upper_bound=maximum,
                                      conditional_p_lower_bound=minimum_p,
                                      exceeds_gate=minimum_p > upper)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reviewed", type=Path)
    args = parser.parse_args()
    print(json.dumps(dict(small_controls=self_test(), partitions=128, refinement_block_width=5, cases=[
        certify(args.reviewed, "c000002", "CD8_T_cells", 3),
        certify(args.reviewed, "c000007", "B_cells", 2),
        certify(args.reviewed, "c000009", "Naive_CD4_T_cells", 3),
    ]), indent=2, allow_nan=False))
