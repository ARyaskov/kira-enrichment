#!/usr/bin/env python3
"""Audit production readiness or enforce the release workflow's narrower policy."""

import argparse
import json
import os
from pathlib import Path
import sys


# Keep exact inventory values here. A new or missing status needs review.
KNOWN_LIMITATIONS = {
    "adaptive_multilevel_gsea": "experimental_route_specific_intervals_coverage_gate_failed",
    "competitor_biological_benchmarks": "unmeasured",
    "external_statistical_compatibility": "synthetic_passed_pbmc3k_three_standard_budget_failures_high_precision_passed",
    "fdr_calibration": "ora_calibration_and_gsea_simulations_executed",
}
# These describe evidence from previous runs. Current CI, security, fuzzing,
# native builds and SBOM jobs must succeed before this policy can be used.
PRIOR_RUN = {
    "hosted_release": "gated_unverified",
    "linux_aarch64_neon": "sealed_storage_and_ora_runtime_verified_full_matrix_pending",
    "windows_and_macos": "macos_arm64_native_verified_windows_pending",
    "security_and_fuzz_validation": "local_asan_lsan_miri_and_dependency_checks_verified",
}
WORKFLOW_REPORT = KNOWN_LIMITATIONS | PRIOR_RUN
REQUIRED = (*WORKFLOW_REPORT, "crates_io_publish_dry_run")
JOBS = ("ci", "security", "statistics", "parser-fuzz", "metadata", "builds", "sbom")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workflow", action="store_true", help="Require successful jobs and report known gaps")
    args = parser.parse_args()
    inventory = json.loads(Path("docs/features.json").read_text(encoding="utf-8"))
    if inventory["schema_version"] != 1:
        raise ValueError("Unsupported release inventory schema")
    results = inventory["features"]
    if args.workflow:
        needs = json.loads(os.environ["RELEASE_NEEDS"])
        for job in JOBS:
            if needs.get(job, {}).get("result") != "success":
                raise RuntimeError(f"Missing or unsuccessful release prerequisite: {job}")

    blocked = False
    notes = []
    for name in REQUIRED:
        state = results.get(name, "missing")
        if state == "release_verified":
            continue
        if args.workflow and name in WORKFLOW_REPORT and state == WORKFLOW_REPORT[name]:
            category = "Known scientific limitation" if name in KNOWN_LIMITATIONS else "Prior run inventory"
            print(f"::warning::{category} {name} = {state}")
            notes.append(f"- {category} `{name}` = `{state}`")
        else:
            print(f"Release requirement {name}: {state}", file=sys.stderr)
            blocked = True
    if notes and (summary := os.environ.get("GITHUB_STEP_SUMMARY")):
        with open(summary, "a", encoding="utf-8") as stream:
            print("## Open validation requirements", *notes, sep="\n", file=stream)
    return int(blocked)


if __name__ == "__main__":
    sys.exit(main())
