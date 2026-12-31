#!/usr/bin/env python3
"""Independently probe both tails for every missed calibration setting."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from calibrate_gsea_multilevel import (
    FIXED_PILOT, HOLDOUT_STUDY, STUDIES, Study, coverage_metrics, diagnostic_rows,
    exact_tails, prepare, previous_interval, sha256,
)

START = 900_000
COUNT = 4096


def missed(work):
    # Keep the original follow-ups even when the current short run passes.
    # Include newly missed settings without treating a forced run as a
    # replacement for a failed adaptive gate.
    archive = Path(__file__).resolve().parents[1] / "benchmarks/gsea-conditional-intervals.json"
    cases = json.loads(archive.read_text())["directions"]["cases"]
    settings = {(c["study"], c["term"], c["replicates"], c["fixed"]) for c in cases}
    for start in (100000, 200000, 600000, 700000):
        data = json.loads((work / f"holdout-{start}.json").read_text())
        assert data["seed_range_inclusive"] == [start, start + 127]
        for study, route, term in data["route_specific_gate"]["failed"]:
            # Adaptive and varying pilot use exactly the same estimation
            # streams conditional on being routed. Probe that law once.
            settings.add((study, term, 16 if route == "isolated_more_replicates" else 8,
                          route == "isolated_fixed_pilot"))
    follow = json.loads((work / "followup.json").read_text())
    assert follow["start_seed"] == 300000 and follow["count"] == 2048
    for case in follow["cases"]:
        if not case["summary"]["intervals"]["route_specific"]["holds_preregistered_coverage_criterion"]:
            settings.add((case["study"], case["term"], case["replicates"], case["fixed"]))
    return sorted(settings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--diagnostic-binary", type=Path, required=True)
    args = parser.parse_args()
    binary, diagnostic = args.binary.resolve(), args.diagnostic_binary.resolve()
    if not __debug__:
        parser.error("validation requires Python assertions")
    settings = missed(args.work)
    studies = {s.name: s for s in (*STUDIES, HOLDOUT_STUDY)}

    def check(setting):
        name, term, reps, fixed = setting
        s = studies[name]
        trial = Study(name, s.ranks, s.weight, s.direction, {term: s.sets[term]})
        theory = exact_tails(trial)
        truth = math.log(theory[term]["exact_tail"])
        with TemporaryDirectory() as tmp:
            source = prepare(binary, Path(tmp) / "inputs", trial)
            rows = diagnostic_rows(diagnostic, source, trial, theory, START, COUNT, reps,
                                   FIXED_PILOT if fixed else None)[term]
        summary = coverage_metrics(theory[term], rows, reps)
        assert summary["multilevel_resolved"] == COUNT
        for method in ("route_specific", "previous_route_specific"):
            bounds = [(r["diagnostic_log_lower"], r["diagnostic_log_upper"])
                      if method == "route_specific" else previous_interval(r, reps) for r in rows]
            metric = summary["intervals"][method]
            metric["entirely_below_truth"] = sum(hi < truth for _, hi in bounds)
            metric["entirely_above_truth"] = sum(lo > truth for lo, _ in bounds)
            assert metric["entirely_below_truth"] + metric["entirely_above_truth"] + metric["covered"] == COUNT
        return dict(study=name, term=term, replicates=reps, fixed=fixed,
                    exact_tail=theory[term]["exact_tail"], summary=summary)

    with ThreadPoolExecutor(max_workers=3) as pool:
        cases = list(pool.map(check, settings))
    report = dict(start_seed=START, count=COUNT, binary_sha256=sha256(binary),
                  diagnostic_sha256=sha256(diagnostic), cases=cases)
    print(json.dumps(report, indent=2, allow_nan=False))
    return int(any(not c["summary"]["intervals"]["route_specific"]["holds_preregistered_coverage_criterion"]
                   for c in cases))


if __name__ == "__main__":
    raise SystemExit(main())
