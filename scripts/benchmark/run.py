#!/usr/bin/env python3
"""Measure standalone release examples on Linux with GNU time."""

import argparse
import json
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile


def read_host_field(path, key):
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        name, found, value = line.partition(":")
        if found and name.strip() == key:
            return value.strip()
    return None


def run(binary, command_args, scratch):
    counters = scratch / "counters.tsv"
    result = subprocess.run(
        ["/usr/bin/time", "-o", str(counters), "-f", "%e\t%U\t%S\t%M", binary, *command_args],
        check=True, text=True, capture_output=True, timeout=180,
    )
    wall, user, system, rss = counters.read_text(encoding="utf-8").strip().split("\t")
    return json.loads(result.stdout) | {
        "process_wall_s": float(wall),
        "process_user_s": float(user),
        "process_system_s": float(system),
        "peak_rss_kib": int(rss),
    }


def summarize(rows, keys):
    return {
        key: {
            "median": statistics.median(values),
            "minimum": min(values),
            "maximum": max(values),
        }
        for key in keys
        for values in [[row[key] for row in rows]]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--example-dir", type=Path, default=Path("target/release/examples"))
    parser.add_argument("--repetitions", type=int, default=5)
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("repetitions must be positive")

    measurements = {}
    with tempfile.TemporaryDirectory(prefix="kira-bench-") as directory:
        scratch = Path(directory)
        for threads in (1, 4):
            for example in ("ora", "gsea"):
                binary = args.example_dir / (example + "_measure")
                case = f"{example}_{threads}_threads"
                example_args = ["--temp-database", str(scratch / "generated.kenrich")] if example == "ora" else ["simple"]
                example_args += ["--threads", str(threads)]
                rows = [run(binary, example_args, scratch) for _ in range(args.repetitions)]
                metrics = ["process_wall_s", "process_user_s", "process_system_s", "peak_rss_kib"]
                metrics += ["ora_ms", "build_ms", "save_ms", "open_ms"] if example == "ora" else ["analysis_ms"]
                measurements[case] = {"runs": rows, "summary": summarize(rows, metrics)}
        calibration = run(args.example_dir / "gsea_measure", ["calibration"], scratch)

    output = {
        "host": {
            "processor": read_host_field("/proc/cpuinfo", "model name"),
            "total_memory": read_host_field("/proc/meminfo", "MemTotal"),
            "architecture": platform.machine(),
            "kernel": platform.release(),
            "rustc": subprocess.run(["rustc", "--version"], check=True, text=True, capture_output=True).stdout.strip(),
        },
        "repetitions": args.repetitions,
        "measurements": measurements,
        "rare_tail_calibration": calibration,
    }
    with args.output.open("x", encoding="utf-8") as result:
        json.dump(output, result, indent=2, sort_keys=True)
        result.write("\n")


if __name__ == "__main__":
    main()
