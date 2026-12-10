#!/usr/bin/env python3
"""Reject release while required production validation remains outstanding."""

import json
from pathlib import Path
import sys


REQUIRED = (
    "adaptive_multilevel_gsea",
    "hosted_release",
    "crates_io_publish_dry_run",
    "competitor_biological_benchmarks",
    "linux_aarch64_neon",
    "windows_and_macos",
    "external_statistical_compatibility",
    "fdr_calibration",
    "security_and_fuzz_validation",
)


def main():
    with Path("docs/features.json").open(encoding="utf-8") as stream:
        inventory = json.load(stream)
    results = inventory["features"]
    gaps = [(name, results.get(name, "missing")) for name in REQUIRED if results.get(name) != "release_verified"]
    for name, state in gaps:
        print(f"Release requirement {name}: {state}", file=sys.stderr)
    return int(bool(gaps))


if __name__ == "__main__":
    sys.exit(main())
