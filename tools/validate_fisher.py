#!/usr/bin/env python3
"""Compare the release CLI's ORA results against SciPy and exact integer masses."""

from argparse import ArgumentParser
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import math
import subprocess

import scipy
from scipy.stats import fisher_exact, hypergeom


ALTERNATIVES = ("greater", "less", "two-sided")


def combination_margins(population, foreground):
    """Yield every realizable overlap for every nonempty effective set size."""
    for size in range(1, population + 1):
        for overlap in range(max(0, foreground + size - population), min(foreground, size) + 1):
            yield size, overlap


def cli(binary, *arguments):
    completed = subprocess.run(
        [binary, *arguments], check=True, capture_output=True, text=True, timeout=60
    )
    return json.loads(completed.stdout)


def genes_file(path, genes):
    # An intentional duplicate exercises deduplication at the public boundary.
    identifiers = ["gene_id", *genes, genes[0]]
    path.write_text("\n".join(identifiers) + "\n", encoding="utf-8")


@cache
def masses(population, foreground, size):
    """Integer numerators of the hypergeometric mass, independent of Rust log ratios."""
    return {
        x: math.comb(size, x) * math.comb(population - size, foreground - x)
        for x in range(max(0, foreground + size - population), min(foreground, size) + 1)
    }


def exact_log_probability(population, foreground, size, overlap, alternative):
    support = masses(population, foreground, size)
    if alternative == "greater":
        mass = sum(value for count, value in support.items() if count >= overlap)
    elif alternative == "less":
        mass = sum(value for count, value in support.items() if count <= overlap)
    else:
        mass = sum(value for value in support.values() if value <= support[overlap])
    return math.log(mass) - math.log(math.comb(population, foreground))


def exact_bh(log_p):
    ranked = sorted(log_p, key=log_p.get)
    adjusted, running = {}, 0.0
    for rank, term in reversed(list(enumerate(ranked, start=1))):
        running = min(running, log_p[term] + math.log(len(ranked) / rank))
        adjusted[term] = running
    return adjusted


def bounded_error(actual, expected, tolerance, context):
    error = abs(actual - expected)
    if not math.isfinite(error) or error > tolerance:
        raise ValueError(f"{context}: got {actual}, expected {expected}, absolute error {error}")
    return error


def scenario(binary, directory, name, population, foreground, cases, metrics):
    directory.mkdir()
    database = directory / "oracle.kenrich"
    gmt_file = directory / "terms.gmt"
    foreground_file = directory / "foreground.tsv"
    universe_file = directory / "universe.tsv"
    universe = [f"GENE{i:05}" for i in range(population)]
    genes_file(universe_file, universe)
    selected = universe[:foreground]
    genes_file(foreground_file, selected)

    terms, rows = {}, []
    for index, (size, overlap) in enumerate(cases):
        term = f"SET{index:05}"
        effective = selected[:overlap] + universe[foreground : foreground + size - overlap]
        original = effective + ["OUTSIDE_EXPERIMENTAL_UNIVERSE"] * (index % 2)
        rows.append("\t".join([term, "Synthetic Fisher oracle", *original]))
        terms[term] = (size, overlap, len(original), selected[:overlap])
    gmt_file.write_text("\n".join(rows) + "\n", encoding="utf-8")
    cli(
        binary, "db", "build", "--species", "synthetic_fixture", "--taxonomy-id", "9606",
        "--gmt", gmt_file, "--genes", universe_file,
        "--resource-release", "oracle-v1", "--output", database,
    )

    for alternative in ALTERNATIVES:
        result = cli(
            binary, "ora", "--db", database, "--genes", foreground_file,
            "--universe", universe_file, "--adjust", "bh", "--alternative", alternative,
            "--min-size", "1", "--max-size", str(population),
        )
        observed_rows = {row["id"]: row for row in result["results"]}
        if len(result["results"]) != len(terms) or observed_rows.keys() != terms.keys():
            raise ValueError(f"{name}/{alternative}: tested terms do not match the oracle family")
        reference_log_p = {
            term: exact_log_probability(population, foreground, size, overlap, alternative)
            for term, (size, overlap, _, _) in terms.items()
        }
        reference_bh = exact_bh(reference_log_p)
        for term, (size, overlap, original, expected_genes) in terms.items():
            row = observed_rows[term]
            context = f"{name}/{alternative}/{term}/N={population},n={foreground},K={size},k={overlap}"
            expected_counts = (population, foreground, original, size, overlap, len(terms))
            observed_counts = (
                row["population"], row["foreground"], row["original_size"],
                row["effective_size"], row["overlap"], row["family_size"],
            )
            if observed_counts != expected_counts or row["genes"] != expected_genes:
                raise ValueError(f"{context}: wrong counts, tested family, or supporting genes")

            ref_p = reference_log_p[term]
            err = bounded_error(row["log_p"], ref_p, 2e-9, f"{context}: exact log p")
            metrics["max_absolute_log_p_error"] = max(metrics["max_absolute_log_p_error"], err)
            err = bounded_error(row["log_adjusted_p"], reference_bh[term], 2e-9, f"{context}: BH")
            metrics["max_absolute_log_bh_error"] = max(metrics["max_absolute_log_bh_error"], err)
            scipy_alternative = alternative
            table = [
                [overlap, foreground - overlap],
                [size - overlap, population - size - foreground + overlap],
            ]
            oracle = fisher_exact(table, alternative=scipy_alternative)
            err = bounded_error(row["p_value"], oracle.pvalue, 5e-12, f"{context}: SciPy Fisher")
            metrics["max_absolute_scipy_fisher_error"] = max(
                metrics["max_absolute_scipy_fisher_error"], err
            )
            if alternative != "two-sided":
                tail = hypergeom.sf if alternative == "greater" else hypergeom.cdf
                bound = overlap - 1 if alternative == "greater" else overlap
                hyper_p = tail(bound, population, size, foreground)
                err = bounded_error(row["p_value"], hyper_p, 5e-12, f"{context}: SciPy hypergeom")
                metrics["max_absolute_scipy_hypergeom_error"] = max(
                    metrics["max_absolute_scipy_hypergeom_error"], err
                )
            if math.isnan(oracle.statistic) or math.isinf(oracle.statistic):
                if row["odds_ratio"] is not None or row["odds_ratio_infinite"] != math.isinf(oracle.statistic):
                    raise ValueError(f"{context}: wrong undefined/infinite odds ratio")
            else:
                if row["odds_ratio_infinite"]:
                    raise ValueError(f"{context}: finite sample odds ratio flagged infinite")
                bounded_error(row["odds_ratio"], oracle.statistic, 1e-12, f"{context}: odds ratio")
            metrics["tested_rows"] += 1
            metrics["underflow_with_finite_log"] += int(row["p_value"] == 0 and math.isfinite(row["log_p"]))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="path to the built kira-enrichment binary")
    args = parser.parse_args()
    cases = [
        ("small", 12, 5, list(combination_margins(12, 5))),
        ("all_foreground", 7, 7, list(combination_margins(7, 7))),
        ("dense_and_rare", 2000, 1000, [
            (1, 0), (1, 1), (15, 10), (700, 350), (1000, 0), (1000, 1000),
            (1960, 970), (1978, 990), (2000, 1000),
        ]),
    ]
    metrics = {
        "scipy_version": scipy.__version__,
        "scenarios": len(cases),
        "alternatives": list(ALTERNATIVES),
        "tested_rows": 0,
        "underflow_with_finite_log": 0,
        "max_absolute_log_p_error": 0.0,
        "max_absolute_log_bh_error": 0.0,
        "max_absolute_scipy_fisher_error": 0.0,
        "max_absolute_scipy_hypergeom_error": 0.0,
    }
    with TemporaryDirectory(prefix="kira-fisher-oracle-") as tmp:
        for name, population, foreground, terms in cases:
            scenario(args.binary.resolve(), Path(tmp) / name, name, population, foreground, terms, metrics)
    print(json.dumps(metrics, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
