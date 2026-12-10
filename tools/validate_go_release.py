#!/usr/bin/env python3
"""Check yeast GO import and a ribosomal-symbol ORA positive control offline."""

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


TARGETS = ("GO:0002181", "GO:0003735", "GO:0005737")
RIBOSOMAL_SYMBOL = re.compile(r"RP[LS]\d+[AB]?")


def read_ontology(obo):
    terms = {}
    term = None
    for line in obo.read_text(encoding="utf-8").splitlines():
        if line.startswith("["):
            term = {} if line == "[Term]" else None
        if term is None:
            continue
        key, _, field = line.partition(": ")
        if key == "id":
            terms[field] = term
        elif key in ("namespace", "is_obsolete"):
            term[key] = field
        elif key in ("is_a", "alt_id"):
            term.setdefault(key, []).append(field.split()[0])
        elif key == "relationship":
            relation, target, *_ = field.split()
            if relation in ("part_of", "BFO:0000050"):
                term.setdefault("parents", []).append(target)
    return terms


def members_for_targets(terms, annotations):
    aliases = {alias: term for term, info in terms.items() for alias in info.get("alt_id", [])}
    children = defaultdict(set)
    for child, info in terms.items():
        if info.get("is_obsolete") == "true":
            continue
        for parent in info.get("is_a", []) + info.get("parents", []):
            parent = aliases.get(parent, parent)
            if parent in terms and info["namespace"] == terms[parent].get("namespace"):
                children[parent].add(child)
    direct = defaultdict(set)
    universe = set()
    foreground = set()
    with gzip.open(annotations, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("!"):
                continue
            source, accession, symbol, relation, term, _, evidence, *fields = line.rstrip("\r\n").split("\t")
            taxon = fields[5].split("|")[0].split(":")[1]
            term = aliases.get(term, term)
            if (
                taxon != "559292" or relation.startswith("NOT|") or evidence == "ND"
                or term not in terms or terms[term].get("is_obsolete") == "true"
            ):
                continue
            key = f"{source}:{accession}"
            direct[term].add(key)
            universe.add(key)
            if RIBOSOMAL_SYMBOL.fullmatch(symbol):
                foreground.add(key)
    members = {}
    for term in TARGETS:
        seen = {term}
        pending = [term]
        while pending:
            for child in children[pending.pop()] - seen:
                seen.add(child)
                pending.append(child)
        members[term] = set().union(*(direct[child] for child in seen))
    return universe, foreground, members


def run(binary, *args):
    result = subprocess.run(
        [binary, *args], check=True, text=True, capture_output=True, timeout=120
    )
    return json.loads(result.stdout)


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def hypergeometric(N, K, n, k):
    numerator = sum(math.comb(K, x) * math.comb(N - K, n - x) for x in range(k, min(n, K) + 1))
    return numerator / math.comb(N, n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("obo", type=Path)
    parser.add_argument("gaf", type=Path)
    parser.add_argument("--release", required=True)
    args = parser.parse_args()
    terms = read_ontology(args.obo)
    annotations = members_for_targets(terms, args.gaf)
    universe, foreground, expected = annotations
    output = {
        "species": "Saccharomyces cerevisiae", "taxonomy_id": 559292, "release": args.release,
        "resource_sha256": {"obo": sha256(args.obo), "gaf": sha256(args.gaf)},
        "background": "genes with positive non-ND annotations in the pinned yeast GAF",
        "foreground": "annotated yeast genes with symbols matching RP[LS] followed by a number and optional A or B",
    }
    with TemporaryDirectory(prefix="kira-yeast-go-") as tmp:
        directory = Path(tmp)
        db = directory / "go.kenrich"
        bg = directory / "background.tsv"
        fg = directory / "foreground.tsv"
        bg.write_text("\n".join(sorted(universe)) + "\n", encoding="utf-8")
        fg.write_text("\n".join(sorted(foreground)) + "\n", encoding="utf-8")
        start = perf_counter()
        metadata = run(
            args.binary, "db", "build", "--species", output["species"], "--taxonomy-id", "559292",
            "--id-type", "sgd-qualified", "--go-obo", args.obo, "--go-gaf", args.gaf,
            "--resource-release", args.release, "--output", db,
        )
        output["build_process_seconds"] = perf_counter() - start
        assert metadata == run(args.binary, "db", "validate", db)
        assert metadata["gene_count"] == len(universe)
        output["database_bytes"] = db.stat().st_size
        output["ontology_terms"] = metadata["ontology_terms"]
        output["collections"] = metadata["collections"]
        start = perf_counter()
        ora = run(
            args.binary, "ora", "--db", db, "--genes", fg, "--universe", bg,
            "--min-size", "10", "--max-size", "500",
        )["results"]
        output["ora_process_seconds"] = perf_counter() - start
        indexed = {row["id"]: row for row in ora}
        for term, membership in expected.items():
            collection = {"biological_process": "go-bp", "molecular_function": "go-mf", "cellular_component": "go-cc"}
            returned = run(
                args.binary, "members", "--db", db, "--collection",
                collection[terms[term]["namespace"]], "--term", term,
            )["genes"]
            assert set(returned) == membership, term
            if 10 <= len(membership) <= 500:
                overlap = len(membership & foreground)
                actual = indexed[term]
                assert actual["overlap"] == overlap, term
                expected_p = hypergeometric(len(universe), len(membership), len(foreground), overlap)
                assert math.isclose(actual["p_value"], expected_p, rel_tol=1e-10), term
        output["validated_propagated_terms"] = {term: len(genes) for term, genes in expected.items()}
        output["tested_genes"] = len(universe)
        output["foreground_size"] = len(foreground)
        output["tested_terms"] = len(ora)
        output["significant_terms"] = sum(row["adjusted_p"] <= 0.05 for row in ora)
        output["first_result"] = {key: ora[0][key] for key in ("id", "name", "collection", "overlap", "adjusted_p")}
    print(json.dumps(output, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
