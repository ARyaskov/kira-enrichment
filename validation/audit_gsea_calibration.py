#!/usr/bin/env python3
"""Assess sampling fluctuations separately from the unchanged GSEA gates."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy import stats

from replicate_gsea import CONFIRMATION, PLAN, RESIDUAL, load_plan, phase_options, trial_for
from calibrate_gsea_multilevel import (
    adaptive_rows, conditional_probability, exact_tails, prepare, sha256, skew_adjusted, validate_row, wilson,
)
from summarize_gsea_intervals import gate

FIELDS = ("log_p_value", "diagnostic_log_lower", "diagnostic_log_upper", "evaluations",
          "levels", "log_monte_carlo_se", "multilevel_replicates_nonzero")
OUTCOMES = ("covered", "entirely_below", "entirely_above")


def holm(p_values):
    """Control family-wise error without assuming independent tests."""
    adjusted = np.empty(len(p_values))
    running = 0.
    for rank, i in enumerate(np.argsort(p_values)):
        running = max(running, (len(p_values) - rank) * p_values[i])
        adjusted[i] = min(1., running)
    return adjusted.tolist()


def distribution(n):
    counts = [x for x in range(n + 1) if gate(x, n)]
    return dict(allowed=[counts[0], counts[-1]],
                miss_probability=float(stats.binom.cdf(counts[0] - 1, n, .95)
                                       + stats.binom.sf(counts[-1], n, .95)))


def events(values):
    """-1 is an interval entirely below truth, +1 entirely above."""
    n = len(values)
    hits = int(np.count_nonzero(values == 0))
    assert hits + int(np.count_nonzero(abs(values) == 1)) == n
    bounds = wilson(hits, n)
    passed = .90 <= hits / n <= .99 and bounds[0] <= .95 <= bounds[1]
    assert passed == gate(hits, n)
    return dict(n=n, covered=hits, coverage=hits / n, wilson95=bounds,
                entirely_below=int(np.count_nonzero(values == -1)),
                entirely_above=int(np.count_nonzero(values == 1)), passed=passed)


def tests(values, errors):
    result = {}
    counts = events(values)
    for name, nominal in zip(OUTCOMES, (.95, .025, .025)):
        k = counts[name]
        test = stats.binomtest(k, len(values), nominal)
        result[name] = dict(observed=k / len(values), expected=nominal, p=float(test.pvalue),
                            exact95=list(map(float, test.proportion_ci())))
    result["relative_bias"] = dict(observed=float(np.mean(errors)), expected=0.,
                                   p=float(stats.ttest_1samp(errors, 0.).pvalue),
                                   mcse=float(stats.sem(errors)))
    return result


def paired(a, b):
    first_only = int(np.sum((a == 0) & (b != 0)))
    second_only = int(np.sum((a != 0) & (b == 0)))
    both = first_only + second_only
    return dict(varying_only_covered=first_only, fixed_only_covered=second_only,
                mcnemar_exact_p=float(stats.binomtest(first_only, both).pvalue) if both else 1.)


def contrast(values):
    n = len(values)
    estimate, se = float(np.mean(values)), float(stats.sem(values))
    radius = stats.t.ppf(.975, n - 1) * se
    return dict(mean=estimate, mcse=se, ci95=[estimate - radius, estimate + radius])


def joint(before, after):
    """Treat one seed, including both pilots and every setting, as one observation."""
    old = before.mean(axis=0)
    new = after.mean(axis=0)
    return dict(before=contrast(old), after=contrast(new), reduction=contrast(old - new),
                before_coverage=contrast((before == 0).mean(axis=0)),
                after_coverage=contrast((after == 0).mean(axis=0)))


def check_plan(plan, phase=PLAN):
    archive = read(PLAN.parents[1] / plan["reference"])
    expected = {(c["study"], c["term"], c["replicates"], c["fixed"])
                for c in archive["directions"]["cases"]}
    actual = [(s, t, n, f) for s, terms, n, f in plan["cases"] for t in terms]
    assert set(actual) == expected and len(actual) == len(expected) == 7
    assert len(plan["cases"]) == 6
    assert plan["cases"][:2] == [["positive_skew", ["Top"], 8, f] for f in (False, True)]
    starts = {PLAN: [1000000, 2000000], CONFIRMATION: [3000000, 4000000],
              RESIDUAL: [5000000, 6000000]}
    assert plan["replication_starts"] == starts[phase]
    assert plan["replication_count"] == 8192
    return archive


def read(path):
    return json.loads(path.read_text())


def batch(path, study, theory, reps, count, adaptive, legacy):
    target = math.log(theory[next(iter(study.sets))]["exact_tail"])
    values, errors, widths, pit = [], [], [], []
    levels = Counter()
    clipped = adjusted = 0
    moments = []
    points = hashlib.sha256()
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as stream:
        for i, line in enumerate(stream):
            digest.update(line)
            rows = json.loads(line)
            assert len(rows) == len(study.sets) and {r["id"] for r in rows} == study.sets.keys()
            first = rows[0]
            assert sum(not r["reused_multilevel_estimate"] for r in rows) == 1
            for r in rows:
                validate_row(study, theory[r["id"]], r, legacy=legacy)
                assert r["status"] == "multilevel" and r["inference_route"] == "multilevel"
                assert r["multilevel_replicates_completed"] == r["multilevel_replicates_nonzero"] == reps
                assert r["conditional_lognormal"] and 0 < r["evaluations"] <= 2_000_000
                assert all(r[k] == first[k] for k in FIELDS)
                assert math.log(theory[r["id"]]["exact_tail"]) == target
                assert not r["edge_strata"] and skew_adjusted(r) == (not legacy)
                stable = {k: val for k, val in r.items()
                          if k not in ("diagnostic_log_lower", "diagnostic_log_upper", "product_skew_adjusted")}
                points.update(json.dumps(stable, sort_keys=True, allow_nan=False).encode())
            if i < len(adaptive):
                a = adaptive[i]
                assert a["inference_route"] == "multilevel" and a["screen_extreme_samples"] < 25
                assert all(a[k] == first[k] for k in FIELDS)
            lo, hi = first["diagnostic_log_lower"], first["diagnostic_log_upper"]
            log_p = first["log_p_value"]
            avg, variance = first["replicate_log_moments"]
            moments.append((avg, variance))
            adjusted += skew_adjusted(first)
            q = conditional_probability(reps, variance, target - avg)
            pit.append(q)
            outcome = int(lo > target) - int(hi < target)
            if lo == log_p or hi == log_p or hi == 0.:
                clipped += 1
            elif legacy:
                assert outcome == int(q < .025) - int(q > .975)
            values.append(outcome)
            errors.append(math.expm1(log_p - target))
            widths.append(math.exp(hi) - math.exp(lo))
            levels[first["levels"]] += 1
    assert len(values) == count
    v, err, q = np.asarray(values), np.array(errors), np.array(pit)
    # All paired comparisons use unclipped base and corrected decisions.
    # For these trials the upper endpoint is far below zero. If clipping
    # could affect coverage of the old interval, stop rather than impute.
    assert not clipped
    base = (q < .025).astype(int) - (q > .975).astype(int)
    assert np.all((base == 0) | (base == np.sign(err)))
    summary = dict(**events(v), resolved=count, adaptive_matches=len(adaptive),
                   relative_bias=float(err.mean()), bias_mcse=float(stats.sem(err)),
                   relative_rmse=float(np.sqrt(np.mean(err**2))),
                   median_width=float(np.median(widths)), levels=levels, clipped=clipped,
                   uncorrected=events(base), adjusted=adjusted, point_sha256=points.hexdigest(),
                   raw_rows_sha256=digest.hexdigest())
    return summary, v, err, base, moments


def evaluate(work, binary, phase=PLAN, legacy=False):
    plan = load_plan(phase)
    archive = check_plan(plan, phase)
    meta = read(work / "manifest.json")
    assert meta["binary_sha256"] == sha256(binary) and meta["plan_sha256"] == sha256(phase)
    assert len(meta["files"]) == 2 * len(plan["cases"])
    cases, outcomes, checks, controls = [], [], [], []
    count = plan["replication_count"]
    for i, case in enumerate(plan["cases"]):
        study = trial_for(case)
        theory = exact_tails(study)
        name, terms, reps, fixed = case
        info = dict(study=name, terms=terms, replicates=reps, fixed=fixed, theory=theory, batches=[])
        signs, deviations, reference, moments = [], [], [], []
        for start in plan["replication_starts"]:
            path = work / f"trial-{i}-{start}.jsonl.gz"
            assert sha256(path) == meta["files"][path.name]
            adaptive = []
            if name == "positive_skew" and not fixed:
                with TemporaryDirectory() as tmp:
                    args = prepare(binary, Path(tmp) / "cli", study)
                    adaptive = adaptive_rows(binary, args, study, theory, range(start, start + 128),
                                             legacy=legacy)[terms[0]]
            block, values, errors, base, logs = batch(path, study, theory, reps, count, adaptive, legacy)
            reference.append(base)
            moments.extend(logs)
            block["start"] = start
            if fixed:
                assert len(block["levels"]) == 1
            info["batches"].append(block)
            signs.append(values)
            deviations.append(errors)
        v = np.concatenate(signs)
        controls.append(np.concatenate(reference))
        info["uncorrected"] = events(controls[-1])
        if fixed:
            # For a fixed pilot, R Cov(sample mean, sample variance)
            # equals the third central moment of one iid log replicate.
            m, var = np.asarray(moments).T
            info["log_skew_diagnostic"] = contrast(reps * (m - m.mean()) * (var - var.mean())
                                                   / var.mean()**1.5)
        info["combined"] = events(v)
        info["tests"] = tests(v, np.concatenate(deviations))
        for key, test in info["tests"].items():
            def difference(block):
                value = block[key] if key == "relative_bias" else block[key] / count
                return value - test["expected"]
            test["same_direction"] = bool(difference(info["batches"][0]) * difference(info["batches"][1]) > 0)
            checks.append(test)
        cases.append(info)
        outcomes.append(v)
        print(name, terms, fixed, "checked", file=sys.stderr, flush=True)

    for test, adjusted in zip(checks, holm([c["p"] for c in checks])):
        test["holm_p"] = adjusted
        test["reproduced_departure"] = adjusted < .05 and test["same_direction"]

    blocks = np.array([[not gate(int(np.sum(w == 0)), 128) for w in v.reshape(-1, 128)]
                       for v in outcomes])
    for case, missed in zip(cases, blocks):
        case["failed_subblocks"] = int(missed.sum())
    hist = np.bincount(blocks.sum(axis=0), minlength=len(cases) + 1)
    original_misses = [list(t) for study in archive["holdouts"]
                       for t in study["route_specific_gate"]["failed"]]
    comparisons = {key: joint(np.asarray(controls)[:, sub], np.asarray(outcomes)[:, sub])
                   for key, sub in (("first", slice(None, count)), ("second", slice(count, None)),
                                    ("combined", slice(None)))}
    return dict(joint=comparisons, plan_sha256=meta["plan_sha256"], binary_sha256=meta["binary_sha256"],
                diagnostic_sha256=meta["diagnostic_sha256"], scipy=scipy.__version__, numpy=np.__version__,
                original_failed_checks=original_misses, cases=cases, paired_top=paired(*outcomes[:2]),
                ideal_gate={str(n): distribution(n) for n in (128, 2048, 4096, count, 2 * count)},
                missed_settings_per_joint_128_block=hist.tolist(),
                all_new_gates_passed=all(c["combined"]["passed"] and all(b["passed"] for b in c["batches"])
                                         for c in cases))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("binary", type=Path)
    mode = parser.add_mutually_exclusive_group()
    phase_options(mode)
    mode.add_argument("--legacy", action="store_true", help="verify the original unadjusted binary")
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    report = evaluate(args.work, args.binary.resolve(), args.phase, args.legacy)
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(0 if report["all_new_gates_passed"] else 1)
