#!/usr/bin/env python3
"""Check any new failed 4096-draw settings outside the original six laws."""

import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from replicate_gsea import PLAN, prepare, sha256, trial_for
from calibrate_gsea_multilevel import FIXED_PILOT, diagnostic_rows, exact_tails
from summarize_gsea_intervals import gate

STARTS = (7000000, 8000000)
COUNT = 8192


def followup(directions, binary, diagnostic):
    archive = json.loads(directions.read_text())
    assert archive["start_seed"] == 900000 and archive["count"] == 4096
    assert archive["binary_sha256"] == sha256(binary)
    assert archive["diagnostic_sha256"] == sha256(diagnostic)
    original = {(s, t, r, f) for s, terms, r, f in json.loads(PLAN.read_text())["cases"] for t in terms}
    cases = []
    for c in archive["cases"]:
        name, term, reps, fixed = key = tuple(c[k] for k in ("study", "term", "replicates", "fixed"))
        covered = c["summary"]["intervals"]["route_specific"]["covered"]
        if key in original or gate(covered, 4096):
            continue
        study = trial_for((name, [term], reps, fixed))
        theory = exact_tails(study)
        assert theory[term]["exact_tail"] == c["exact_tail"]
        truth = math.log(c["exact_tail"])
        blocks = []
        with TemporaryDirectory() as tmp:
            args = prepare(binary, Path(tmp) / "inputs", study)
            for start in STARTS:
                rows = diagnostic_rows(diagnostic, args, study, theory, start, COUNT, reps,
                                       FIXED_PILOT if fixed else None)[term]
                assert len(rows) == COUNT and all(r["status"] == "multilevel" for r in rows)
                below = sum(r["diagnostic_log_upper"] < truth for r in rows)
                above = sum(r["diagnostic_log_lower"] > truth for r in rows)
                hits = COUNT - below - above
                blocks.append(dict(start=start, n=COUNT, entirely_below=below, entirely_above=above,
                                   covered=hits, passed=gate(hits, COUNT)))
        total = sum(b["covered"] for b in blocks)
        cases.append(dict(setting=key, exact_tail=c["exact_tail"], prior_covered=covered,
                          blocks=blocks, covered=total, passed=gate(total, 2 * COUNT)))
    return dict(cases=cases, binary_sha256=sha256(binary), diagnostic_sha256=sha256(diagnostic),
                passed=all(c["passed"] and all(b["passed"] for b in c["blocks"]) for c in cases))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directions", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--diagnostic-binary", required=True, type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("validation requires Python assertions")
    result = followup(args.directions, args.binary.resolve(), args.diagnostic_binary.resolve())
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["passed"] else 1)
