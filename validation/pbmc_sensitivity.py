#!/usr/bin/env python3
"""Audit small PBMC tails on a separate native seed range and enumerate pairs."""

import argparse
from collections import Counter
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, stdev
import subprocess

import numpy as np

from pbmc_tail_oracle import TOLERANCE, dense_extrema, fgsea_weights, integer_weights


def pair_null(weights, observed, inclusive_sign):
    """Visit every pair. Between hits the walk only decreases."""
    threshold, _ = dense_extrema(weights, observed)
    assert threshold > 1 / 2 and len(observed) == 2
    values = np.array(weights, dtype=np.float64)
    misses = len(weights) - 2
    positions = np.arange(len(weights))
    positive = balanced = extreme = 0
    for first, weight in enumerate(values[:-1]):
        total = weight + values[first + 1:]
        fraction = np.divide(weight, total, out=np.full_like(total, .5), where=total != 0)
        second_drop = (positions[first + 1:] - 1) / misses
        peak = np.maximum(fraction - first / misses, 1 - second_drop)
        trough = np.minimum(-first / misses, fraction - second_drop)
        positive += int(np.count_nonzero(peak + trough > TOLERANCE))
        balanced += int(np.count_nonzero(np.abs(peak + trough) <= TOLERANCE))
        extreme += int(np.count_nonzero(peak >= float(threshold) - TOLERANCE))
    eligible = positive + (balanced if inclusive_sign else 0)
    return dict(observed=float(threshold), pairs=math.comb(len(weights), 2), extreme=extreme,
                positive=positive, balanced=balanced, eligible=eligible, p=extreme / eligible)


def check_pairs():
    weights = [10, 8, 8, 0, 0, 3, 7, 9]
    pairs = [dense_extrema(weights, (i, j)) for j in range(1, len(weights)) for i in range(j)]
    for hits in ((0, 1), (0, 4), (1, 3)):
        threshold = dense_extrema(weights, hits)[0]
        result = pair_null(weights, hits, False)
        assert result["positive"] == sum(h > -l for h, l in pairs)
        assert result["balanced"] == sum(h == -l for h, l in pairs)
        assert result["extreme"] == sum(h >= threshold for h, _ in pairs)


def run(binary, root, contrast, term, target, start):
    work = root / f"ref-{contrast}" / "matched_inputs"
    values = []
    outcomes = Counter()
    strata = Counter()
    evaluations = []
    covered = intervals = 0
    for seed in range(start, start + 128):
        output = json.loads(subprocess.check_output([
            binary, "gsea-multilevel", "--db", root / "human.kenrich",
            "--ranking", work / "ranking.rnk", "--universe", work / "ranking-universe.tsv",
            "--min-size", "1", "--max-size", "500", "--weight", "1",
            "--permutations", "1000", "--seed", str(seed),
        ]))
        row, = (r for r in output["results"] if r["id"] == term)
        outcomes[row["computation_outcome"]] += 1
        strata[row["edge_strata"]] += 1
        evaluations.append(row["evaluations"])
        assert 0 <= row["evaluations"] <= 2_000_000
        if row["p_value"] is not None:
            values.append(row["p_value"])
            if row["inference_route"] == "permutation":
                assert row["diagnostic_log_lower"] is None and row["diagnostic_log_upper"] is None
                continue
            intervals += 1
            assert row["diagnostic_log_lower"] <= row["log_p_value"] <= row["diagnostic_log_upper"]
            covered += row["diagnostic_log_lower"] <= math.log(target) <= row["diagnostic_log_upper"]
    return dict(contrast=contrast, term=term, target=target, attempts=sum(outcomes.values()),
                outcomes=outcomes, edge_strata=strata, max_evaluations=max(evaluations),
                diagnostic_intervals=intervals, diagnostic_covered=covered, relative_rmse=math.sqrt(mean((p / target - 1)**2 for p in values)),
                resolved=len(values), mean_p=mean(values),
                mcse=stdev(values) / math.sqrt(len(values)), relative_bias=mean(values) / target - 1,
                within_factor_three=sum(target / 3 <= p <= 3 * target for p in values))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--reviewed", type=Path, required=True)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--start", type=int, default=400000)
    args = parser.parse_args()
    if args.start < 400000:
        parser.error("use a range disjoint from the calibration runs")
    check_pairs()
    root = args.reviewed
    oracle = json.loads(args.oracle.read_text())
    evidence = dict(seed_range_inclusive=[args.start, args.start + 127],
                    binary_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), trials=[])
    for case in oracle["results"]:
        contrast = case["contrast"]
        request = root / f"ref-{contrast}" / "matched_inputs" / "request.json"
        assert hashlib.sha256(request.read_bytes()).hexdigest() == case["reference_request_sha256"]
        evidence["trials"].append(run(args.binary, root, contrast, case["term"],
                                      case["models"][0]["exact_numerator_estimate"], args.start))
    for contrast, term in (("c000003", "FCGR3A-positive_monocytes"), ("c000007", "B_cells")):
        request = root / f"ref-{contrast}" / "matched_inputs" / "request.json"
        cfg = json.loads(request.read_bytes(), parse_float=Decimal)["gsea"]
        ranks = cfg["ranking"]
        assert cfg["weight"] == 1 and ranks == sorted(ranks, key=lambda x: (-x[1], x[0]))
        hits = tuple(i for i, (name, _) in enumerate(ranks) if name in cfg["sets"][term])
        scores = [score for _, score in ranks]
        native = pair_null(integer_weights(scores), hits, False)
        reference = pair_null(fgsea_weights(scores)[0], hits, True)
        trial = run(args.binary, root, contrast, term, native["p"], args.start)
        trial.update(decimal_pairs=native, rescaled_pairs=reference,
                     reference_request_sha256=hashlib.sha256(request.read_bytes()).hexdigest())
        evidence["trials"].append(trial)
    print(json.dumps(evidence, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
