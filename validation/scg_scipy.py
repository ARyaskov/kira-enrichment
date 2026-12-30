"""Compare independent SciPy laws with the SCG bundle from a synthetic MEX."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np
import scipy
from scipy import stats

binary, root = map(Path, sys.argv[1:3])
root.mkdir()
source = root / "mex"
source.mkdir()
group_size = 24
j = np.arange(group_size)
data = np.array(
    [
        [1 + j % 7 + 18, 1 + j % 4],
        [1 + j % 6, 1 + j % 5 + 11],
        [j % 3, j % 3],
        [j % 2, j % 8],
        [j * 0 + 15, j * 0 + 15],
    ],
    dtype=int,
).reshape(-1, group_size * 2)
ids = ["up", "down", "zero", "mixed", "flat"]
with (source / "matrix.mtx").open("w") as out:
    out.write(
        f"%%MatrixMarket matrix coordinate integer general\n{len(data)} {data.shape[1]} {np.count_nonzero(data)}\n"
    )
    for gene, cell in zip(*np.nonzero(data)):
        out.write(f"{gene + 1} {cell + 1} {data[gene, cell]}\n")
(source / "features.tsv").write_text(
    "".join(f"{g}\t{g}\tGene Expression\n" for g in ids)
)
cells = [f"cell-{i}" for i in range(data.shape[1])]
(source / "barcodes.tsv").write_text("".join(f"{c}\n" for c in cells))
annotations = root / "annotations.tsv"
annotations.write_text(
    "barcode\tgroup\n"
    + "".join(f"{c}\t{'A' if i < group_size else 'B'}\n" for i, c in enumerate(cells))
)

checks = {
    "scipy": scipy.__version__,
    "numpy": np.__version__,
    "n_group": group_size,
    "methods": {},
}
for method in ("welch", "wilcoxon"):
    output = root / method
    cmd = [
        str(binary),
        "markers",
        "--input",
        str(source),
        "--metadata",
        str(annotations),
        "--out",
        str(output),
        "--group-by",
        "group",
        "--group",
        "A",
        "--reference",
        "B",
        "--method",
        method,
        "--export-enrichment",
        "--taxonomy-id",
        "9606",
        "--gene-id-namespace",
        "fixture_id",
    ]
    if method == "wilcoxon":
        cmd += ["--pvalue-method", "asymptotic", "--continuity-correction"]
    subprocess.run(cmd, check=True)
    contrast = output / "enrichment/contrasts/c000001"
    with (contrast / "all_tested_genes.tsv").open(newline="") as table:
        output_rows = {r["gene_id"]: r for r in csv.DictReader(table, delimiter="\t")}
    assert set(output_rows) == set(ids)
    assert output_rows["flat"]["status"] == "zero_variance"
    probs, scores = [], []
    for id, gene in zip(ids[:-1], data):
        a, b = gene[:group_size], gene[group_size:]
        if method == "welch":
            expected = stats.ttest_ind(a, b, equal_var=False)
            scores.append(expected.statistic)
        else:
            expected = stats.mannwhitneyu(
                a, b, alternative="two-sided", method="asymptotic", use_continuity=True
            )
            ranks = stats.rankdata(gene, method="average")
            _, tie_sizes = np.unique(gene, return_counts=True)
            n, na = len(gene), len(a)
            var = (
                na
                * len(b)
                * (n + 1)
                / 12
                * (1 - np.sum(tie_sizes**3 - tie_sizes) / (n**3 - n))
            )
            scores.append((np.sum(ranks[:na]) - na * (n + 1) / 2) / math.sqrt(var))
            assert float(output_rows[id]["u_statistic"]) == expected.statistic
        probs.append(expected.pvalue)
    with (contrast / "ranked_genes.tsv").open(newline="") as table:
        observed_ranking = list(csv.DictReader(table, delimiter="\t"))
    assert [r["gene_id"] for r in observed_ranking] == sorted(
        ids[:-1], key=lambda g: (-scores[ids.index(g)], g)
    )
    expected_adjusted = stats.false_discovery_control(probs, method="bh")
    obs = {
        k: np.array([float(output_rows[g][k]) for g in ids[:-1]])
        for k in ("statistic", "p_value", "p_adjusted", "neg_log10_p")
    }
    expected = {
        "statistic": scores,
        "p_value": probs,
        "p_adjusted": expected_adjusted,
        "neg_log10_p": -np.log10(probs),
    }
    errors = {}
    for key, numerical in expected.items():
        np.testing.assert_allclose(obs[key], numerical, atol=1e-12, rtol=1e-12)
        errors[key] = float(np.max(np.abs(obs[key] - numerical)))
    checks["methods"][method] = {
        "command": cmd,
        "max_absolute_error": errors,
        "tested": 5,
        "valid": 4,
        "zero_variance": 1,
    }
print(json.dumps(checks, indent=2))
