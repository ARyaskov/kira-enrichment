#!/usr/bin/env python3
"""Verify a pinned Reactome human NCBI mapping and an exact ORA positive control."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from validate_go_release import hypergeometric, run, sha256


TARGET = "R-HSA-72702"
CHECKS = (TARGET, "R-HSA-72706", "R-HSA-5368286")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("mapping", type=Path)
    parser.add_argument("--release", required=True)
    args = parser.parse_args()
    memberships = defaultdict(set)
    with args.mapping.open(encoding="utf-8") as stream:
        for line in stream:
            gene, pathway, _, _, _, species = line.rstrip("\r\n").split("\t")
            if species == "Homo sapiens":
                memberships[pathway].add(gene)
    universe = set().union(*memberships.values())
    foreground = memberships[TARGET]
    assert foreground

    with TemporaryDirectory(prefix="kira-reactome-validation-") as tmp:
        directory = Path(tmp)
        database = directory / "reactome.kenrich"
        bg = directory / "background.tsv"
        fg = directory / "foreground.tsv"
        bg.write_text("\n".join(sorted(universe)) + "\n", encoding="utf-8")
        fg.write_text("\n".join(sorted(foreground)) + "\n", encoding="utf-8")
        start = perf_counter()
        built = run(
            args.binary, "db", "build", "--species", "Homo sapiens", "--taxonomy-id", "9606",
            "--id-type", "ncbi-gene", "--reactome", args.mapping, "--resource-release", args.release,
            "--output", database,
        )
        build_seconds = perf_counter() - start
        assert built["collections"] == {"reactome": len(memberships)}
        assert built["gene_count"] == len(universe)
        assert built == run(args.binary, "db", "validate", database)
        start = perf_counter()
        results = run(
            args.binary, "ora", "--db", database, "--genes", fg, "--universe", bg,
            "--min-size", "10", "--max-size", "500",
        )["results"]
        ora_seconds = perf_counter() - start
        by_id = {row["id"]: row for row in results}
        verified = {}
        for term in CHECKS:
            expected = memberships[term]
            found = run(args.binary, "members", "--db", database, "--collection", "reactome", "--term", term)
            assert len(expected) > 0 and set(found["genes"]) == expected, term
            if 10 <= len(expected) <= 500:
                expected_overlap = len(expected & foreground)
                row = by_id[term]
                assert row["overlap"] == expected_overlap, term
                probability = hypergeometric(len(universe), len(expected), len(foreground), expected_overlap)
                assert math.isclose(row["p_value"], probability, rel_tol=1e-10), term
            verified[term] = len(expected)
        result = {
            "species": "Homo sapiens", "release": args.release,
            "resource_sha256": sha256(args.mapping),
            "database_bytes": database.stat().st_size, "build_process_seconds": build_seconds,
            "ora_process_seconds": ora_seconds,
            "background": "human genes present in the pinned Reactome NCBI membership file",
            "foreground": f"members of {TARGET}, selected as a mapping positive control",
            "universe_size": len(universe), "foreground_size": len(foreground),
            "total_gene_sets": len(memberships), "tested_terms": len(results),
            "significant_terms": sum(row["adjusted_p"] <= 0.05 for row in results),
            "validated_memberships": verified,
            "target_overlap": by_id[TARGET]["overlap"],
            "target_adjusted_p": by_id[TARGET]["adjusted_p"],
        }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
