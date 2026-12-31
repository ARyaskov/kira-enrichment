#!/usr/bin/env python3
"""Collect the prespecified disjoint GSEA replications through the public diagnostic."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from calibrate_gsea_multilevel import (
    FIXED_PILOT, HOLDOUT_STUDY, STUDIES, Study, prepare, sha256,
)

PLAN = Path(__file__).with_name("gsea_calibration_plan.json")
CONFIRMATION = PLAN.with_name("gsea_confirmation_plan.json")
RESIDUAL = PLAN.with_name("gsea_residual_plan.json")
STUDY = {s.name: s for s in (*STUDIES, HOLDOUT_STUDY)}


def trial_for(case):
    name, terms, _, _ = case
    s = STUDY[name]
    return Study(name, s.ranks, s.weight, s.direction, {t: s.sets[t] for t in terms})


def phase_options(group):
    group.add_argument("--confirmation", dest="phase", action="store_const", const=CONFIRMATION)
    group.add_argument("--residual", dest="phase", action="store_const", const=RESIDUAL)
    group.set_defaults(phase=PLAN)


def load_plan(phase):
    plan = json.loads(PLAN.read_text())
    if phase != PLAN:
        update = json.loads(phase.read_text())
        if phase == RESIDUAL and update["confirmation_sha256"] != sha256(CONFIRMATION):
            raise RuntimeError("confirmation plan has changed")
        if update["discovery_sha256"] != sha256(PLAN):
            raise RuntimeError("discovery plan has changed")
        plan.update(update)
    return plan


def collect(work, binary, diagnostic, workers, phase):
    plan = load_plan(phase)
    count = plan["replication_count"]
    work.mkdir(parents=True)
    meta = dict(plan_sha256=sha256(phase), binary_sha256=sha256(binary),
                diagnostic_sha256=sha256(diagnostic))

    def batch(index_start):
        index, start = index_start
        case = plan["cases"][index]
        study = trial_for(case)
        path = work / f"trial-{index}-{start}.jsonl.gz"
        with TemporaryDirectory() as tmp:
            args = prepare(binary, Path(tmp) / "inputs", study)
            cmd = [diagnostic, "--db", args[1], "--ranking", args[3], "--weight", str(study.weight),
                   "--score", study.direction, "--start-seed", str(start), "--seeds", str(count),
                   "--replicates", str(case[2])]
            if case[3]:
                cmd.extend(["--fixed-pilot-seed", str(FIXED_PILOT)])
            with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc, gzip.open(path, "wb", compresslevel=1) as out:
                lines = 0
                for line in proc.stdout:
                    out.write(line)
                    lines += 1
                if proc.wait() or lines != count:
                    raise RuntimeError(f"incomplete diagnostic output for {case} at {start}")
        print(path.name, flush=True)
        return path.name, sha256(path)

    jobs = [(i, start) for start in plan["replication_starts"] for i in range(len(plan["cases"]))]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        meta["files"] = dict(pool.map(batch, jobs))
    if meta["binary_sha256"] != sha256(binary) or meta["diagnostic_sha256"] != sha256(diagnostic):
        raise RuntimeError("executables changed during replication")
    (work / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--diagnostic-binary", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    phase_options(parser.add_mutually_exclusive_group())
    args = parser.parse_args()
    collect(args.work, args.binary.resolve(), args.diagnostic_binary.resolve(), args.workers, args.phase)
