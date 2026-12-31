#!/usr/bin/env python3
"""Run bounded Linux ASan campaigns over synthetic parser inputs."""

import argparse
import os
from pathlib import Path
import shutil
import signal
import subprocess
from tempfile import TemporaryDirectory


NIGHTLY = "nightly-2026-10-13"
TARGETS = ("obo", "gaf", "genesets", "pathways", "kenrich")
ROOT = Path(__file__).resolve().parent.parent


def prepare_corpora(root, binary):
    for target in TARGETS:
        (root / target).mkdir()
    shutil.copyfile(ROOT / "tests/fixtures/go.obo", root / "obo/ontology.obo")
    shutil.copyfile(ROOT / "tests/fixtures/go.gaf", root / "gaf/annotations.gaf")
    shutil.copyfile(ROOT / "tests/fixtures/sets.gmt", root / "genesets/gene_sets.gmt")
    (root / "genesets/gene_sets.gmx").write_bytes(
        b"FIRST\tSECOND\nFirst set\tSecond set\nG1\tG2\nG2\tG3\n"
    )
    (root / "genesets/term_pairs").write_bytes(
        b"FIRST\tG1\nFIRST\tG2\n\0FIRST\tFirst set\n"
    )
    (root / "pathways/kegg_links").write_bytes(
        b"hsa:1\tpath:hsa00010\n\0hsa00010\tSynthetic pathway\n"
    )
    (root / "pathways/reactome_links").write_bytes(
        b"1\tR-HSA-900001\thttps://example.org/testing\tSynthetic pathway\tTAS\tHomo sapiens\n"
    )
    (root / "pathways/reactome_hierarchy").write_bytes(
        b"R-HSA-900001\tR-HSA-900002\nR-HSA-900002\tR-HSA-900003\n"
    )
    subprocess.run(
        [
            str(binary), "db", "build", "--species", "Synthetic fixture",
            "--taxonomy-id", "9606", "--resource-release", "fuzz-v1", "--gmt",
            "tests/fixtures/sets.gmt", "--output", str(root / "kenrich/database.kenrich"),
        ],
        cwd=ROOT,
        check=True,
        stdout=subprocess.DEVNULL,
        timeout=30,
    )

    dense = root / "dense.gmt"
    dense.write_text(
        "\t".join(["dense", "Dense incidence", *(f"G{i:04d}" for i in range(513))]) + "\n",
        encoding="ascii",
    )
    subprocess.run(
        [
            str(binary), "db", "build", "--species", "Synthetic fixture",
            "--taxonomy-id", "9606", "--resource-release", "fuzz-v2-dense", "--gmt",
            str(dense), "--output", str(root / "kenrich/dense.kenrich"),
        ],
        cwd=ROOT, check=True, stdout=subprocess.DEVNULL, timeout=30,
    )


def execute(target, corpus, campaign, offline):
    bounds = ["-max_total_time=90", "-runs=1000000"] if campaign else ["-runs=4096"]
    if offline:
        env = os.environ.copy()
        env["CARGO_NET_OFFLINE"] = "true"
    else:
        env = None
    args = [
        "cargo", f"+{NIGHTLY}", "fuzz", "run", "--target", "x86_64-unknown-linux-gnu",
        "--sanitizer", "address", target, str(corpus / target), "--",
        f"-artifact_prefix={corpus}/",
        "-seed=14491", "-max_len=65536", "-timeout=5", "-rss_limit_mb=1024",
        "-malloc_limit_mb=256", "-print_final_stats=1", *bounds,
    ]
    print(f"Running ASan fuzz target {target}", flush=True)
    with subprocess.Popen(args, cwd=ROOT, start_new_session=True, env=env) as child:
        try:
            status = child.wait(timeout=360)
        finally:
            if child.poll() is None:
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                child.wait()
    if status:
        raise subprocess.CalledProcessError(status, args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--target", choices=TARGETS, action="append")
    parser.add_argument("--campaign", action="store_true")
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="kira-fuzz-") as tmp:
        corpus = Path(tmp)
        prepare_corpora(corpus, args.binary.resolve(strict=True))
        for target in args.target or TARGETS:
            execute(target, corpus, args.campaign, args.offline)


if __name__ == "__main__":
    main()
