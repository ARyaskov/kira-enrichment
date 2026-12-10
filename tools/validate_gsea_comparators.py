#!/usr/bin/env python3
"""Compare weighted ES and signed normalization with offline external GSEA tools."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import gseapy
import pandas as pd
import pyfgsea

from validate_go_release import run


def make_database(binary, directory, ranking, pathways):
    genes = directory / "universe.tsv"
    scores = directory / "scores.rnk"
    gmt = directory / "sets.gmt"
    db = directory / "synthetic.kenrich"
    genes.write_text("\n".join(ranking[0]) + "\n", encoding="utf-8")
    ranking.to_csv(scores, sep="\t", header=False, index=False)
    gmt.write_text("".join("\t".join([name, "Synthetic pathway", *members]) + "\n"
                           for name, members in pathways.items()), encoding="utf-8")
    run(
        binary, "db", "build", "--species", "Synthetic fixture", "--taxonomy-id", "9606",
        "--resource-release", "synthetic-v1", "--gmt", gmt, "--genes", genes, "--output", db,
    )
    return ["--db", db, "--ranking", scores, "--universe", genes]


def weighted_check(binary, directory):
    ranking = pd.DataFrame([(f"g{i:03}", (199 - 2 * i) / 9) for i in range(200)])
    positions = {
        "UpMixed": [7, 18, 24, 28, 32, 37, 39, 48, 58, 69, 78, 84, 99, 118, 128, 152],
        "DownMixed": [27, 65, 77, 88, 102, 114, 120, 126, 143, 152, 163, 171, 177, 185, 191, 197],
        "Spread": [3, 16, 23, 42, 58, 72, 85, 96, 117, 122, 144, 156, 175, 199],
    }
    pathways = {name: [f"g{i:03}" for i in hits] for name, hits in positions.items()}
    args = make_database(binary, directory, ranking, pathways)
    start = perf_counter()
    native = run(binary, "gsea-simple", *args, "--min-size", "10", "--max-size", "199",
                 "--permutations", "20000", "--seed", "31")["results"]
    native_seconds = perf_counter() - start
    start = perf_counter()
    gp = gseapy.prerank(
        rnk=ranking, gene_sets=pathways, min_size=10, max_size=199, permutation_num=20000,
        threads=1, seed=13, no_plot=True,
    ).res2d.set_index("Term")
    gseapy_seconds = perf_counter() - start
    start = perf_counter()
    py = pyfgsea.run_gsea(
        ranking, gmt=pathways, min_size=10, max_size=199, sample_size=101, nperm_nes=5000,
        nperm_simple=20000, seed=91,
    ).set_index("Pathway")
    pyfgsea_seconds = perf_counter() - start
    comparisons = []
    for row in native:
        term = row["id"]
        gsea = gp.loc[term]
        fgsea = py.loc[term]
        native_edges = [edge["gene_id"] for edge in row["leading_edge"]]
        assert native_edges == gsea["Lead_genes"].split(";"), term
        for reference in (gsea, fgsea):
            assert math.isclose(row["es"], reference["ES"], rel_tol=0, abs_tol=1e-12), term
            assert math.isclose(row["nes"], reference["NES"], rel_tol=0, abs_tol=0.08), term
        for p in (gsea["NOM p-val"], fgsea["P-value"]):
            assert math.isclose(row["p_value"], p, rel_tol=0, abs_tol=0.035), term
        comparisons.append({
            "id": term,
            "es": [row["es"], float(gsea["ES"]), float(fgsea["ES"])],
            "nes": [row["nes"], float(gsea["NES"]), float(fgsea["NES"])],
            "nominal_p": [row["p_value"], float(gsea["NOM p-val"]), float(fgsea["P-value"])],
            "gseapy_leading_edge_agreement": True,
            "leading_edge_size": len(native_edges),
            "pyfgsea_estimator": str(fgsea["termination_reason"]),
        })
    return {
        "estimates_order": ["kira-enrichment", "GSEApy", "PyFgsea"],
        "seed_order": [31, 13, 91],
        "ranking_size": len(ranking),
        "effective_set_sizes": [len(members) for members in pathways.values()],
        "weight": 1,
        "permutations_per_size": 20000,
        "pyfgsea_nes_draws_per_size": 5000,
        "runtime_seconds": [native_seconds, gseapy_seconds, pyfgsea_seconds],
        "comparisons": comparisons,
    }


def rare_check(binary, directory):
    ranking = pd.DataFrame([(f"g{i:03}", float(12 - i)) for i in range(24)])
    pathways = {"TopFour": [f"g{i:03}" for i in range(4)]}
    args = make_database(binary, directory, ranking, pathways)
    native = run(
        binary, "gsea-multilevel", *args, "--min-size", "4", "--max-size", "23",
        "--weight", "0", "--seed", "7",
    )["results"][0]
    gp = gseapy.prerank(
        rnk=ranking, gene_sets=pathways, min_size=4, max_size=23, permutation_num=1000,
        weight=0, method="multilevel", sample_size=101, seed=19, threads=1, no_plot=True,
    ).res2d.iloc[0]
    py = pyfgsea.run_gsea(
        ranking, gmt=pathways, min_size=4, max_size=23, sample_size=101, gsea_param=0,
        nperm_nes=1000, nperm_simple=1000, seed=31,
    ).iloc[0]
    positive = 0
    for hits in combinations(range(24), 4):
        hit = set(hits)
        walk = 0
        lower, upper = 0, 0
        for gene in range(24):
            walk += 20 if gene in hit else -4
            lower, upper = min(lower, walk), max(upper, walk)
        positive += int(upper > -lower)
    exact = 1 / positive
    estimated = [native["p_value"], float(gp["NOM p-val"]), float(py["P-value"])]
    assert native["status"] == "multilevel", native["status"]
    for probability in estimated:
        assert 1/3 <= probability / exact <= 3, (probability, exact)
    return {
        "estimates_order": ["kira-enrichment", "GSEApy", "PyFgsea"],
        "seed_order": [7, 19, 31],
        "ranking_size": 24,
        "gene_set_size": 4,
        "weight": 0,
        "exact_positive_tail_probability": exact,
        "estimated_p": estimated,
        "native_evaluations": native["evaluations"],
        "native_log_probability_standard_error": native["log_monte_carlo_se"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="kira-gsea-comparators-") as tmp:
        directory = Path(tmp)
        weighted = directory / "weighted"
        rare = directory / "rare"
        weighted.mkdir()
        rare.mkdir()
        output = {
            "gseapy_version": gseapy.__version__, "pyfgsea_version": pyfgsea.__version__,
            "weighted_simple": weighted_check(args.binary.resolve(), weighted),
            "multilevel": rare_check(args.binary.resolve(), rare),
        }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
