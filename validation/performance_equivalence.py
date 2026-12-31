#!/usr/bin/env python3
"""Verify independent study results and full public PBMC rows across two run directories."""
import argparse
import hashlib
import json
from pathlib import Path

VOLATILE = {"wall_seconds", "seconds", "binary_sha256", "diagnostic_binary_sha256", "diagnostic_sha256"}


def normalized(obj):
    if isinstance(obj, list):
        return [normalized(x) for x in obj]
    if isinstance(obj, dict):
        return {k: normalized(v) for k, v in obj.items() if k not in VOLATILE}
    return obj


def sha(obj):
    text = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(text.encode()).hexdigest()


def equal(label, first, second):
    if sha(first) != sha(second):
        raise ValueError(f"Scientific mismatch in {label}")
    return sha(first)


def read(path):
    return json.loads(path.read_bytes())


def run(before, after):
    output = {"ignored_study_fields": sorted(VOLATILE), "studies": {}, "pbmc": {}}
    for name in ["baseline", "holdout-100000", "holdout-200000", "followup", "fdr"]:
        left, right = [read(path/(name+".json")) for path in (before, after)]
        entry = {"identical_sha256": equal(name, normalized(left), normalized(right))}
        if "route_specific_gate" in right:
            entry["coverage"] = right["route_specific_gate"]
        if name == "followup":
            entry["route_specific_passed"] = sum(
                case["summary"]["intervals"]["route_specific"]["holds_preregistered_coverage_criterion"]
                is True for case in right["cases"])
            entry["cases"] = len(right["cases"])
            entry["seeds_per_case"] = right["count"]
        output["studies"][name] = entry
    for budget in ("pbmc", "pbmc-precise"):
        a, b = before/budget, after/budget
        left, right = [read(path/"pbmc3k.json") for path in (a, b)]
        # Stage records include local working paths, executable identities and timings.
        check = equal(budget, *[{k: v for k, v in x.items() if k not in ("stages", "binary_sha256")}
                                for x in (left, right)])
        files = [sorted(p.relative_to(d) for p in (d/"combined").rglob("results.json")) for d in (a, b)]
        if files[0] != files[1] or len(files[0]) != 18:
            raise ValueError("Expected nine ORA and nine GSEA results")
        hashes = {str(p): equal(p, read(a/p), read(b/p)) for p in files[0]}
        output["pbmc"][budget] = dict(original=left["total_checks"], candidate=right["total_checks"],
                                     original_binaries=left["binary_sha256"], candidate_binaries=right["binary_sha256"],
                                     resources=right["resources"], identical_summary_sha256=check,
                                     identical_row_file_sha256=hashes)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.before, args.after), indent=2, sort_keys=True))
