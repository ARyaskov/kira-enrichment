#!/usr/bin/env python3
"""Measure same-input owned and verified mmap opening on Linux."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import time

from run import measure, read_host_field
from tempfile import TemporaryDirectory


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def command(binary, snapshot, mode, *extra):
    return [binary.resolve(), "--db", snapshot, "--reader", mode, *extra]


def memory(pid):
    try:
        fields = Path(f"/proc/{pid}/smaps_rollup").read_text(encoding="ascii").splitlines()
    except (FileNotFoundError, PermissionError):
        return None
    metrics = {}
    for line in fields:
        key, delimiter, value = line.partition(":")
        if delimiter and key in {"Rss", "Pss", "Private_Clean", "Private_Dirty"}:
            amount, unit = value.split()
            assert unit == "kB"
            metrics[key] = int(amount)
    return {
        "rss_kib": metrics["Rss"], "pss_kib": metrics["Pss"],
        "private_kib": metrics["Private_Clean"] + metrics["Private_Dirty"],
    }


def readers(binary, snapshot, expected, mode, count, fd):
    children = []
    try:
        for _ in range(count):
            child = subprocess.Popen(
                command(binary, snapshot, mode, "--hold"),
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, pass_fds=(fd,),
            )
            children.append(child)
        rows = []
        for child in children:
            line = child.stdout.readline()
            if not line:
                raise RuntimeError(f"held {mode} reader failed with exit {child.poll()}")
            report = json.loads(line)
            assert report["counts"] == expected and report["actual_access"] == mode
            rows.append(report)
        values = [memory(child.pid) for child in children]
        totals = None if any(value is None for value in values) else {
            key: sum(row[key] for row in values) for key in values[0]
        }
        for child in children:
            child.stdin.write(b"q")
            child.stdin.flush()
        for child in children:
            if child.wait(timeout=15) != 0:
                raise RuntimeError(f"held reader failed with exit {child.returncode}")
        return {"mode": mode, "process_count": count, "total_kib": totals, "per_process": values}
    finally:
        for child in children:
            if child.poll() is None:
                child.kill()
                child.wait()


def summarize(samples):
    keys = ("open_ms", "graph_ms", "process_wall_s", "process_user_s", "process_system_s",
            "peak_rss_kib", "minor_faults", "major_faults")
    return {
        key: {
            "median": statistics.median(row[key] for row in samples),
            "minimum": min(row[key] for row in samples),
            "maximum": max(row[key] for row in samples),
            "median_absolute_deviation": statistics.median(
                abs(row[key] - statistics.median(other[key] for other in samples)) for row in samples),
        }
        for key in keys
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--repeat", type=int, default=7)
    parser.add_argument("--source", action="append", default=[], type=Path,
                        help="Input file whose basename and SHA-256 are recorded")
    parser.add_argument("--revision", required=True)
    parser.add_argument("--toolchain", required=True)
    parser.add_argument("--cpu", help="Host CPU model, needed when the guest does not expose it")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    if platform.system() != "Linux" or not hasattr(os, "memfd_create"):
        parser.error("safe mapping measurements require Linux memfd sealing")

    fingerprint = digest(args.snapshot)
    fd = os.memfd_create("kenrich-benchmark", os.MFD_ALLOW_SEALING)
    with os.fdopen(fd, "w+b") as sealed, args.snapshot.open("rb") as source:
        start = time.perf_counter()
        shutil.copyfileobj(source, sealed, length=1024 * 1024)
        sealed.flush()
        fcntl.fcntl(fd, fcntl.F_ADD_SEALS, fcntl.F_SEAL_WRITE | fcntl.F_SEAL_SHRINK | fcntl.F_SEAL_GROW)
        staging_s = time.perf_counter() - start
        descriptor = f"/proc/self/fd/{fd}"
        with TemporaryDirectory(prefix="kira-open-bench-") as scratch:
            def sample(path, mode, expected_access=None):
                result, metrics = measure(command(args.benchmark, path, mode), Path(scratch), pass_fds=(fd,))
                report = json.loads(result)
                assert report["file_sha256"] == fingerprint
                if expected_access is not None:
                    assert report["actual_access"] == expected_access
                return report | metrics

            # Both first samples follow staging in the same guest. No operating
            # system page cache is cleared and the snapshot was recently read.
            first = {mode: sample(descriptor, mode, mode) for mode in ("owned", "mapped")}
            counts = first["owned"]["counts"]
            ordinary = sample(args.snapshot.resolve(), "auto", "owned")
            samples = {"owned": [], "mapped": []}
            for iteration in range(args.repeat):
                modes = ("owned", "mapped") if iteration % 2 == 0 else ("mapped", "owned")
                for mode in modes:
                    row = sample(descriptor, mode, mode)
                    assert row["counts"] == counts
                    samples[mode].append(row)
        sharing = [readers(args.benchmark, descriptor, counts, mode, n, fd)
                   for n in (1, 2, 4) for mode in ("owned", "mapped")]
    summary = {mode: summarize(rows) for mode, rows in samples.items()}
    print(json.dumps({
        "revision": args.revision, "toolchain": args.toolchain,
        "binary_sha256": digest(args.benchmark),
        "sources": [{"name": path.name, "sha256": digest(path)} for path in args.source],
        "host": {"architecture": platform.machine(), "kernel": platform.release(),
                 "machine": args.cpu or read_host_field("/proc/cpuinfo", "model name"),
                 "guest_total_memory": read_host_field("/proc/meminfo", "MemTotal")},
        "copy_and_seal_seconds": staging_s, "snapshot_sha256": fingerprint,
        "snapshot_size_bytes": args.snapshot.stat().st_size, "counts": counts,
        "first_process_after_staging": first, "ordinary_path_auto": ordinary,
        "runs": samples, "summary": summary, "proportional_memory": sharing,
        "paired_open_time_owned_over_mapped": [
            a["open_ms"] / b["open_ms"] for a, b in zip(samples["owned"], samples["mapped"])
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
