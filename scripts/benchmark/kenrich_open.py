#!/usr/bin/env python3
"""Compare the owned and verified mmap readers using the same sealed Linux snapshot."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
from tempfile import TemporaryDirectory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--repeat", type=int, default=5)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    fd = os.memfd_create("kenrich-benchmark", os.MFD_ALLOW_SEALING)
    with os.fdopen(fd, "w+b") as sealed, args.snapshot.open("rb") as source:
        shutil.copyfileobj(source, sealed, length=1024 * 1024)
        sealed.flush()
        fcntl.fcntl(fd, fcntl.F_ADD_SEALS, fcntl.F_SEAL_WRITE | fcntl.F_SEAL_SHRINK | fcntl.F_SEAL_GROW)
        source.seek(0)
        digest = hashlib.file_digest(source, "sha256").hexdigest()
        samples = {"owned": [], "mapped": []}
        counts = None
        with TemporaryDirectory(prefix="kira-open-bench-") as scratch:
            rss = Path(scratch) / "time.txt"
            for iteration in range(args.repeat):
                modes = ("owned", "mapped") if iteration % 2 == 0 else ("mapped", "owned")
                for mode in modes:
                    result = subprocess.run(
                        ["/usr/bin/time", "-o", rss, "-f", "%M", args.benchmark.resolve(),
                         "--db", f"/proc/self/fd/{fd}", "--reader", mode],
                        pass_fds=(fd,), check=True, capture_output=True, text=True, timeout=120,
                    )
                    sample = json.loads(result.stdout)
                    if counts is None:
                        counts = sample["counts"]
                    if sample["counts"] != counts:
                        raise ValueError("Readers disagree on snapshot counts")
                    samples[mode].append({"open_ms": sample["open_ms"], "peak_rss_kib": int(rss.read_text())})
    summary = {
        mode: {
            key: statistics.median(sample[key] for sample in rows)
            for key in ("open_ms", "peak_rss_kib")
        }
        for mode, rows in samples.items()
    }
    print(json.dumps({
        "snapshot_sha256": digest, "snapshot_size_bytes": args.snapshot.stat().st_size,
        "counts": counts, "runs": samples, "median": summary,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
