#!/usr/bin/env python3
"""Measure standalone release examples on POSIX hosts with per-child wait4 accounting."""

import argparse
import os
import time
import json
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile


def read_host_field(path, key):
    if not Path(path).exists():
        return None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        name, found, value = line.partition(":")
        if found and name.strip() == key:
            return value.strip()
    return None


def run(binary, command_args, scratch):
    result, measurement = measure([binary, *command_args], scratch)
    return json.loads(result) | measurement


def measure(argv, scratch, pass_fds=()):
    """Child CPU, page faults and high-water RSS, independent of driver memory."""
    output = scratch / "stdout"
    with output.open("wb") as stream:
        start = time.perf_counter()
        child = subprocess.Popen(argv, stdout=stream, pass_fds=pass_fds)
        _, status, usage = os.wait4(child.pid, 0)
        wall = time.perf_counter() - start
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, argv)
    divisor = 1024 if platform.system() == "Darwin" else 1
    return output.read_bytes(), {
        "process_wall_s": wall, "process_user_s": usage.ru_utime, "process_system_s": usage.ru_stime,
        "peak_rss_kib": usage.ru_maxrss / divisor, "minor_faults": usage.ru_minflt,
        "major_faults": usage.ru_majflt, "output_bytes": output.stat().st_size,
    }


def host():
    cpu = read_host_field("/proc/cpuinfo", "model name")
    memory = read_host_field("/proc/meminfo", "MemTotal")
    if platform.system() == "Darwin":
        def sysctl(key):
            data = subprocess.run(["sysctl", "-n", key], capture_output=True, text=True)
            return data.stdout.strip() if data.returncode == 0 else None
        cpu, memory = sysctl("machdep.cpu.brand_string"), sysctl("hw.memsize")
    return {"processor": cpu, "total_memory": memory, "architecture": platform.machine(),
            "kernel": platform.release(), "os": platform.system(),
            "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip()}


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
        "host": host(),
        "repetitions": args.repetitions,
        "measurements": measurements,
        "rare_tail_calibration": calibration,
    }
    with args.output.open("x", encoding="utf-8") as result:
        json.dump(output, result, indent=2, sort_keys=True)
        result.write("\n")


if __name__ == "__main__":
    main()
