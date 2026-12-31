#!/usr/bin/env python3
"""Join paired public runs without overwriting any historical gate decision."""

import argparse
import json
from pathlib import Path
from statistics import median

from replicate_gsea import CONFIRMATION, PLAN, RESIDUAL, load_plan, sha256
from audit_gsea_followup import COUNT, STARTS as NEW_STARTS
from summarize_gsea_intervals import QUALITY, STARTS, gate, index, read, select

ARCHIVE = Path(__file__).resolve().parents[1] / "benchmarks/gsea-conditional-intervals.json"


def scientific(data):
    if isinstance(data, list):
        return [scientific(x) for x in data]
    if isinstance(data, dict):
        return {k: scientific(v) for k, v in data.items()
                if k not in ("wall_seconds", "binary_sha256", "diagnostic_binary_sha256",
                             "diagnostic_sha256", "extended_holdout_sha256", "platform")}
    return data


def paired_suite(old, new, start):
    assert old["seed_range_inclusive"] == new["seed_range_inclusive"] == [start, start + 127]
    assert old["coverage_criterion"] == new["coverage_criterion"]
    before, after = index(old), index(new)
    assert before.keys() == after.keys()
    widths, failed, changes = [], [], []
    for key, row in after.items():
        ref = before[key]
        assert all(row.get(k) == ref.get(k) for k in (*QUALITY, "evaluations", "exact_tail")), key
        n = row["multilevel_resolved"]
        if n < 100:
            continue
        passed = gate(row["covered"], n)
        assert passed == row["holds_preregistered_coverage_criterion"]
        widths.append(row["median_probability_width"] / ref["median_probability_width"])
        if not passed:
            failed.append(list(key))
        if not passed or row["covered"] != ref["covered"]:
            changes.append(dict(setting=key, n=n, before=ref["covered"], after=row["covered"],
                                passed=passed))
    assert len(widths) == 78 and not new["route_specific_gate"]["missing_prior_checks"]
    assert sorted(failed) == sorted(new["route_specific_gate"]["failed"])
    return dict(start=start, compared=len(after), passed=len(widths) - len(failed),
                eligible=len(widths), changed_or_failed=changes, median_width_ratio=median(widths))


def extended(old, new, count):
    assert old["count"] == new["count"] == count and old["start_seed"] == new["start_seed"]
    fields = ("study", "term", "replicates", "fixed", "exact_tail")
    prior = {tuple(c[k] for k in fields): c["summary"] for c in old["cases"]}
    rows = []
    for c in new["cases"]:
        s = c["summary"]
        b = prior.pop(tuple(c[k] for k in fields), None)
        if b is not None:
            assert all(s[k] == b[k] for k in b if k != "intervals")
        metric = s["intervals"]["route_specific"]
        assert s["multilevel_resolved"] == count
        assert gate(metric["covered"], count) == metric["holds_preregistered_coverage_criterion"]
        rows.append(dict(**select(c, *fields), before=b["intervals"]["route_specific"] if b else None,
                         after=metric))
    assert not prior
    return rows


def check_replication(run, pair, phase):
    plan = load_plan(phase)
    for key in ("binary_sha256", "diagnostic_sha256"):
        assert run[key] == pair["followup"][key]
    assert run["plan_sha256"] == sha256(phase)
    passed = True
    for case, spec in zip(run["cases"], plan["cases"], strict=True):
        assert [case[k] for k in ("study", "terms", "replicates", "fixed")] == spec
        blocks = case["batches"]
        assert [b["start"] for b in blocks] == plan["replication_starts"]
        for b in blocks:
            assert b["resolved"] == b["n"] == plan["replication_count"]
        for k in ("covered", "entirely_above", "entirely_below", "n"):
            assert case["combined"][k] == sum(b[k] for b in blocks)
        for row in [*blocks, case["combined"]]:
            assert row["covered"] + row["entirely_above"] + row["entirely_below"] == row["n"]
            assert row["passed"] == gate(row["covered"], row["n"])
            passed &= row["passed"]
    assert passed == run["all_new_gates_passed"]


def check_followup(data, directions, after):
    for k in ("binary_sha256", "diagnostic_sha256"):
        assert data[k] == after["followup"][k]
    required = {tuple(c[k] for k in ("study", "term", "replicates", "fixed")): c
                for c in directions if c["before"] is None
                and not c["after"]["holds_preregistered_coverage_criterion"]}
    ok = True
    for case in data["cases"]:
        c = required.pop(tuple(case["setting"]))
        assert case["prior_covered"] == c["after"]["covered"]
        assert case["exact_tail"] == c["exact_tail"]
        assert [b["start"] for b in case["blocks"]] == list(NEW_STARTS)
        for b in case["blocks"]:
            assert b["n"] == COUNT == b["covered"] + b["entirely_above"] + b["entirely_below"]
            assert b["passed"] == gate(b["covered"], COUNT)
            ok &= b["passed"]
        assert case["covered"] == sum(b["covered"] for b in case["blocks"])
        assert case["passed"] == gate(case["covered"], COUNT * len(NEW_STARTS))
        ok &= case["passed"]
    assert not required and ok == data["passed"]


def summarize(work):
    before = read(work / "paired.json")
    after = read(work / "post/paired.json")
    assert scientific(before) == scientific(read(ARCHIVE))
    assert before["baseline"] == after["baseline"]
    assert before["families"]["scenarios"] == after["families"]["scenarios"]
    suites = [paired_suite(b, a, s)
              for b, a, s in zip(before["holdouts"], after["holdouts"], STARTS, strict=True)]
    follow = extended(before["followup"], after["followup"], 2048)
    directions = extended(before["directions"], after["directions"], 4096)
    additional = read(work / "new.json")
    check_followup(additional, directions, after)
    discovery, replay, confirmation, residual = [
        read(work / f"{name}.json") for name in ("legacy", "replay", "confirm", "residual")]
    check_replication(discovery, before, PLAN)
    check_replication(replay, after, PLAN)
    check_replication(confirmation, after, CONFIRMATION)
    check_replication(residual, after, RESIDUAL)
    original_pass = all(s["passed"] == s["eligible"] for s in suites)
    original_pass &= all(r["after"]["holds_preregistered_coverage_criterion"]
                         for r in follow + directions)
    assert original_pass == after["all_passed"]
    for b, a in zip(discovery["cases"], replay["cases"], strict=True):
        assert b["combined"] == a["uncorrected"]
        for u, v in zip(b["batches"], a["batches"], strict=True):
            for key in ("start", "point_sha256", "relative_bias", "relative_rmse", "levels",
                        "resolved", "uncorrected", "adaptive_matches"):
                assert u[key] == v[key]
    return dict(reproduced_archive=True, unchanged_baseline_and_fdr=True,
                holdouts=suites, followup=follow, directions=directions, new_settings=additional,
                discovery=discovery, replay=replay, confirmation=confirmation, residual=residual,
                passed=after["all_passed"] and additional["passed"] and replay["all_new_gates_passed"]
                and confirmation["all_new_gates_passed"] and residual["all_new_gates_passed"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    result = summarize(args.work)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["passed"] else 1)
