#!/usr/bin/env python3
"""Audit paired intervals and retain every preregistered failure."""

import argparse
import hashlib
import json
from pathlib import Path

from summarize_gsea_recheck import holdout, read, select

REFERENCE = Path(__file__).resolve().parents[1] / "benchmarks/gsea-stratified.json"
STARTS = (100000, 200000, 600000, 700000)
QUALITY = ("attempts", "resolved", "multilevel_routed", "multilevel_resolved",
           "computation_outcomes", "relative_bias", "relative_bias_mcse", "relative_rmse", "log_rmse")


def gate(covered, n):
    # Invert the score test directly, independently of the Wilson endpoints.
    return (.90 <= covered / n <= .99
            and (covered - n * .95)**2 <= 1.959963984540054**2 * n * .95 * .05)


def index(study):
    rows = {(r["study"], route, r["term"]): r for route, terms in study["routes"].items()
            for r in terms}
    assert len(rows) == 92
    return rows


def paired(study, reference):
    rows, previous = index(study), index(reference)
    assert rows.keys() == previous.keys()
    same_range = study["seed_range_inclusive"] == reference["seed_range_inclusive"]
    assert study["coverage_criterion"] == reference["coverage_criterion"]
    failed = []
    eligible = 0
    for key, row in rows.items():
        old = previous[key]
        assert row["exact_tail"] == old["exact_tail"] and row["attempts"] == old["attempts"] == 128
        n = row["multilevel_resolved"]
        assert n == row["multilevel_routed"]
        assert (n >= 100) == (old["multilevel_resolved"] >= 100)
        if same_range:
            assert all(row.get(k) == old.get(k) for k in QUALITY), key
            if n:
                assert row["alternatives_covered"]["previous_route_specific"] == old["covered"], key
        if n >= 100:
            eligible += 1
            passed = gate(row["covered"], n)
            assert passed == row["holds_preregistered_coverage_criterion"]
            if not passed:
                failed.append(list(key))
    result = study["route_specific_gate"]
    assert eligible == result["tested"] == 78 and not result["missing_prior_checks"]
    assert sorted(failed) == sorted(result["failed"])
    return not failed


def summarize(work):
    old = read(REFERENCE)
    previous = {h["seed_range_inclusive"][0]: h for h in old["holdouts"]}
    assert set(previous) == set(STARTS[:-1])
    baseline = read(work / "baseline.json")
    assert baseline == old["baseline"]
    families = read(work / "fdr.json")
    assert families["scenarios"] == old["families"]["scenarios"]
    follow = read(work / "followup.json")
    assert follow["start_seed"] == 300000 and follow["count"] == 2048
    assert follow["binary_sha256"] == families["binary_sha256"]
    assert len(follow["cases"]) == len(old["followup"]["cases"]) == 8
    failed = []
    for case, prior in zip(follow["cases"], old["followup"]["cases"]):
        fields = ("study", "term", "replicates", "fixed", "exact_tail")
        assert select(case, *fields) == select(prior, *fields)
        row, before = case["summary"], prior["summary"]
        assert all(row[k] == before[k] for k in before if k != "intervals")
        assert row["multilevel_resolved"] == 2048
        estimates = row["intervals"]
        assert estimates["previous_route_specific"]["covered"] == before["intervals"]["route_specific"]["covered"]
        current = estimates["route_specific"]
        ok = gate(current["covered"], 2048)
        assert ok == current["holds_preregistered_coverage_criterion"]
        if not ok:
            failed.append(select(case, *fields))
    suites = []
    passed = not failed
    for start in STARTS:
        full = read(work / f"holdout-{start}.json")
        assert full["suite"] == "full"
        assert full["budget_control"] == baseline["budget_control"]
        assert full["equal_weighted_tail_control"] == baseline["equal_weighted_tail_control"]
        suite = holdout(full)
        assert suite["seed_range_inclusive"] == [start, start + 127]
        assert suite["binary_sha256"] == families["binary_sha256"]
        assert suite["diagnostic_binary_sha256"] == follow["diagnostic_sha256"]
        passed &= paired(suite, previous.get(start, previous[STARTS[0]]))
        for (name, route, term), row in index(suite).items():
            data = full["studies"][name]["routes"][route]["terms"][term]
            row["evaluations"] = data["evaluations"]
            if row["multilevel_resolved"]:
                row["previous_median_probability_width"] = data["intervals"]["previous_route_specific"]["median_probability_width"]
        suites.append(suite)
    # Audit the exact set of failed settings on a disjoint stream. Keep
    # the original gate decisions even when a long follow-up passes.
    expected = {(s, t, 16 if r == "isolated_more_replicates" else 8, r == "isolated_fixed_pilot")
                for suite in suites for s, r, t in suite["route_specific_gate"]["failed"]}
    expected.update((c["study"], c["term"], c["replicates"], c["fixed"]) for c in failed)
    archive = read(REFERENCE.with_name("gsea-conditional-intervals.json"))
    expected.update((c["study"], c["term"], c["replicates"], c["fixed"])
                    for c in archive["directions"]["cases"])
    directions = read(work / "directions.json")
    assert directions["start_seed"] == 900000 and directions["count"] == 4096
    assert directions["binary_sha256"] == follow["binary_sha256"]
    assert directions["diagnostic_sha256"] == follow["diagnostic_sha256"]
    for case in directions["cases"]:
        expected.remove((case["study"], case["term"], case["replicates"], case["fixed"]))
        assert case["summary"]["multilevel_resolved"] == 4096
        metric = case["summary"]["intervals"]["route_specific"]
        assert metric["entirely_below_truth"] + metric["entirely_above_truth"] + metric["covered"] == 4096
        ok = gate(metric["covered"], 4096)
        assert ok == metric["holds_preregistered_coverage_criterion"]
        passed &= ok
    assert not expected
    return dict(all_passed=passed, failed_followup=failed, directions=directions,
                reference_sha256=hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
                holdouts=suites, followup=follow, baseline=baseline, families=families)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    result = summarize(args.work)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["all_passed"] else 1)
