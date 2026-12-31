#!/usr/bin/env python3
"""Follow up the missed 128-seed diagnostics without replacing their gates."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from calibrate_gsea_multilevel import (
    FIXED_PILOT, HOLDOUT_STUDY, STUDIES, Study, coverage_metrics,
    diagnostic_rows, exact_tails, prepare, sha256,
)

# Specific diagnostic controls and failures from both 128-seed studies.
# The fixed and varying versions of Weak have the same zero-cut law.
CASES = (
    ("positive_skew", "Weak", 8, False),
    ("positive_skew", "Top", 8, False),
    ("positive_skew", "Top", 8, True),
    ("weighted_signed_tied_ranks", "DiscreteTieA", 8, True),
    ("unweighted_signed", "NearTail", 8, True),
    ("unweighted_positive", "TopThree", 16, False),
    ("quadratic_weight_negative", "BottomFour", 16, False),
    ("quadratic_weight_negative", "BottomFour", 8, False),
)
START = 300_000
COUNT = 2048


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--diagnostic-binary", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    binary, diagnostic = args.binary.resolve(), args.diagnostic_binary.resolve()
    studies = {s.name: s for s in (*STUDIES, HOLDOUT_STUDY)}
    report = dict(start_seed=START, count=COUNT, binary_sha256=sha256(binary),
                  diagnostic_sha256=sha256(diagnostic), cases=[])
    passed = True
    with TemporaryDirectory() as tmp:
        for index, (name, term, reps, fixed) in enumerate(CASES):
            study = studies[name]
            trial = Study(name, study.ranks, study.weight, study.direction, {term: study.sets[term]})
            theory = exact_tails(trial)
            source = prepare(binary, Path(tmp) / str(index), trial)
            rows = diagnostic_rows(diagnostic, source, trial, theory, START, COUNT, reps,
                                   FIXED_PILOT if fixed else None)[term]
            result = coverage_metrics(theory[term], rows, reps)
            report["cases"].append(dict(study=name, term=term, replicates=reps, fixed=fixed,
                                        exact_tail=theory[term]["exact_tail"], summary=result))
            passed &= result["intervals"]["route_specific"]["holds_preregistered_coverage_criterion"] is True
    print(json.dumps(report, indent=2, allow_nan=False))
    return int(not passed)


if __name__ == "__main__":
    raise SystemExit(main())
