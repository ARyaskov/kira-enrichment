"""Measure standalone SCG evidence export on a reproducible synthetic input."""

import argparse
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import time
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("binary", type=Path)
parser.add_argument("work", type=Path)
args = parser.parse_args()
work = args.work
work.mkdir(parents=True)
source = work / "input"
source.mkdir()
n_cells, n_genes = 130, 256
with (source / "matrix.mtx").open("w") as file:
    file.write(
        f"%%MatrixMarket matrix coordinate integer general\n{n_genes} {n_cells} {n_genes * n_cells}\n"
    )
    for cell in range(n_cells):
        for gene in range(n_genes):
            file.write(f"{gene + 1} {cell + 1} {1 + (gene * 11 + cell * 17) % 31}\n")
(source / "barcodes.tsv").write_text(
    "".join(f"cell-{cell}\n" for cell in range(n_cells))
)
(source / "genes.tsv").write_text(
    "".join(f"gene-{gene}\tGene {gene}\n" for gene in range(n_genes))
)
meta = work / "annotations.tsv"
meta.write_text(
    "barcode\tcluster\n"
    + "".join(f"cell-{cell}\tgroup-{cell:03}\n" for cell in range(n_cells))
)
_, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
resource.setrlimit(resource.RLIMIT_NOFILE, (32, hard))
results = {}
for label, export in [("off", False), ("on", True)]:
    output = work / label
    command = [
        str(args.binary),
        "markers",
        "--input",
        str(source),
        "--metadata",
        str(meta),
        "--out",
        str(output),
        "--group-by",
        "cluster",
        "--threads",
        "1",
        "--pvalue-method",
        "asymptotic",
        "--top",
        "1",
    ]
    if export:
        command += [
            "--export-enrichment",
            "--taxonomy-id",
            "9606",
            "--gene-id-namespace",
            "fixture_id",
        ]
    env = os.environ.copy()
    env["KIRA_STATS"] = "1"
    peak = 0
    start = time.perf_counter()
    with (work / f"{label}.stderr").open("w") as stderr:
        with subprocess.Popen(
            ["/usr/bin/time", "-l", *command], env=env, stderr=stderr
        ) as process:
            while process.poll() is None:
                sampled = 0
                for path in output.glob(".kira-scg-*.tmp/output/capture/*.tsv"):
                    try:
                        sampled += path.stat().st_size
                    except FileNotFoundError:
                        continue
                peak = max(peak, sampled)
                time.sleep(0.005)
            status = process.returncode
    log = (work / f"{label}.stderr").read_text()
    match = re.search(r"(\d+)\s+maximum resident set size", log)
    if status != 0 or not match:
        raise RuntimeError(log)
    rss = int(match[1])
    results[label] = {
        "command": command,
        "elapsed_seconds": time.perf_counter() - start,
        "maximum_resident_set_size_bytes": rss,
        "sampled_peak_spool_bytes": peak,
        "output_bytes": sum(
            path.stat().st_size for path in output.rglob("*") if path.is_file()
        ),
        "expected_total_contrasts": n_cells,
        "expected_genes_per_contrast": n_genes,
        "soft_descriptor_limit": resource.getrlimit(resource.RLIMIT_NOFILE)[0],
    }
    if export:
        manifest = json.loads((output / "enrichment" / "manifest.json").read_text())
        assert len(manifest["contrasts"]) == n_cells
        assert not list(output.glob(".kira-scg-*.tmp"))
        assert not (output / "enrichment" / "capture").exists()
    else:
        assert not (output / "enrichment").exists()

# Kill only our own child while its capture stage is active. A hard kill
# cannot run destructors, so the private test directory owns cleanup.
with tempfile.TemporaryDirectory(prefix="kira-scg-abrupt-") as scratch:
    output = Path(scratch) / "out"
    command = results["on"]["command"].copy()
    command[command.index("--out") + 1] = str(output)
    with subprocess.Popen(command, stdout=subprocess.DEVNULL) as child:
        deadline = time.monotonic() + 30
        while child.poll() is None:
            if any(output.glob(".kira-scg-*.tmp/output/capture/*.tsv")):
                child.kill()
                break
            if time.monotonic() >= deadline:
                child.kill()
                raise TimeoutError("SCG did not reach the private capture stage")
            time.sleep(0.002)
        status = child.wait()
    assert status == -9 and not (output / "enrichment").exists()
    results["interruption"] = {
        "command": command,
        "exit_code": status,
        "public_bundle_exists": (output / "enrichment").exists(),
        "private_staging_present_after_kill": bool(
            list(output.glob(".kira-scg-*.tmp"))
        ),
    }
results["interruption"]["test_scratch_removed_by_harness"] = not Path(scratch).exists()
print(json.dumps(results, indent=2))
