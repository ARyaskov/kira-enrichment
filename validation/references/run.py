#!/usr/bin/env python3
"""Run and audit native enrichment and independent R references on matched inputs."""

import argparse
import csv
from fractions import Fraction
from functools import cache
from itertools import combinations
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
from time import perf_counter

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "fixtures" / "scenarios.json"
ALTERNATIVES = ("greater", "less", "two-sided")
ADJUSTMENTS = ("bh", "by", "bonferroni", "holm", "hochberg", "none")
SEEDS = (31, 73, 149)
ABSOLUTE = 1e-12
LOG = 1e-9


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return [row for row in csv.reader(stream, delimiter="\t") if row]


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def read_genes(path):
    genes = [row[0] for row in read_tsv(path)]
    if genes and genes[0] == "gene_id":
        genes.pop(0)
    if not genes or len(set(genes)) != len(genes) or any(not gene for gene in genes):
        raise ValueError(f"{path}: gene IDs must be unique and nonempty")
    return genes


def read_gmt(path):
    sets = {}
    for term, _description, *genes in read_tsv(path):
        if term in sets or not genes:
            raise ValueError(f"{path}: duplicate or empty term {term!r}")
        sets[term] = sorted(set(genes))
    return sets


def details(rows):
    terms = {r["id"]: r for r in rows}
    if len(terms) != len(rows):
        raise ValueError("duplicate IDs in results")
    return terms


def run_command(command, work, label, log):
    command = list(map(str, command))
    started = perf_counter()
    result = subprocess.run(command, text=True, capture_output=True, timeout=900)
    log.append({"command": command, "seconds": perf_counter() - started, "code": result.returncode})
    (work / f"{label}.stdout").write_text(result.stdout, encoding="utf-8")
    error = work / f"{label}.stderr"
    error.write_text(result.stderr, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"{label} exited {result.returncode}. See {error}.")
    return result.stdout


def report(name, status, **values):
    return {"comparison": name, "status": status, **values}


def error(actual, expected, absolute=ABSOLUTE, relative=None):
    difference = abs(actual - expected)
    return {"actual": actual, "expected": expected, "absolute_error": difference,
            "relative_error": difference / abs(expected) if expected else None,
            "pass": difference <= absolute and (
                relative is None or expected == 0 or difference <= abs(expected) * relative
            )}


def compare_ora(native, ref, adjustment, alternative, corrupt):
    ref = ref or {}
    observed = details(native["results"])
    family_ok = observed.keys() == ref.keys()
    failures = []
    maximum = {}
    significant_matches = 0
    for term in sorted(observed.keys() & ref.keys()):
        row, expected = observed[term], ref[term]
        counts = ("population", "foreground", "effective_size", "overlap")
        membership = (set(row["genes"]) == set(expected["genes"])
                      and all(row[key] == expected[key] for key in counts))
        if not membership or row["family_size"] != len(ref):
            failures.append({"term": term, "issue": "membership, count or family mismatch"})
        raw_log = expected["log_p"] - (0.01 if corrupt and row["overlap"] else 0)
        adjusted = expected["adjusted"][adjustment]
        probability = math.exp(expected["log_p"])
        values = {
            "raw_log": error(row["log_p"], raw_log, LOG),
            "fisher": error(row["p_value"], expected["fisher_p"]),
            "hypergeometric": error(row["p_value"], probability, relative=1e-8 if probability >= 1e-300 else None),
            "adjusted": error(row["adjusted_p"], adjusted),
        }
        values["adjusted_log"] = error(row["log_adjusted_p"], expected["log_adjusted"][adjustment], LOG)
        significant_matches += (row["adjusted_p"] <= 0.05) == (adjusted <= 0.05)
        for metric, comparison in values.items():
            entry = {"term": term, "metric": metric, **comparison}
            if metric not in maximum or comparison["absolute_error"] > maximum[metric]["absolute_error"]:
                maximum[metric] = entry
            if not comparison["pass"]:
                failures.append(entry)
    return report(f"base_R_ORA/{alternative}/{adjustment}",
                  "pass" if family_ok and not failures else "fail",
                  terms=len(observed), expected_terms=len(ref), family_ok=family_ok,
                  finite_logs_underflowing=sum(row["p_value"] == 0 for row in observed.values()),
                  significant_matches=significant_matches, worst=maximum, failures=failures)


def upper_tail(population, foreground, size, overlap):
    """Use exact integer fixed-margin masses for harmonized package diagnostics."""
    mass = sum(math.comb(size, x) * math.comb(population - size, foreground - x)
               for x in range(max(overlap, foreground + size - population, 0),
                              min(size, foreground) + 1))
    return mass / math.comb(population, foreground)


def compare_cluster_profiler(cfg, ref, package):
    ref = ref or {}
    name = "clusterProfiler_enricher"
    if package["status"] != "executed":
        return [report(name, package["status"], reason=package["reason"])]
    observed = details(package["results"])
    rows = []
    for term, result in observed.items():
        overlap, foreground = map(int, result["gene_ratio"].split("/"))
        size, population = map(int, result["bg_ratio"].split("/"))
        margins = dict(population=population, foreground=foreground, effective_size=size, overlap=overlap)
        base = ref.get(term)
        native = {k: base[k] for k in margins} if base else None
        matches = (margins == native and set(result["members"]) == set(base["members"])
                   and set(result["genes"]) == set(base["genes"]))
        expected = upper_tail(population, foreground, size, overlap)
        rows.append({"term": term, "matched": matches, "package_margins": margins,
                     "native_margins": native, "p": error(result["p"], expected, relative=1e-8)})
    ordered = sorted(rows, key=lambda row: row["p"]["expected"])
    running = 1.0
    for index in reversed(range(len(ordered))):
        row = ordered[index]
        running = min(running, row["p"]["expected"] * len(ordered) / (index + 1))
        row["bh"] = error(observed[row["term"]]["adjusted_p"], running, relative=1e-8)
    passed = all(row["p"]["pass"] and row["bh"]["pass"] for row in rows)
    matched = observed.keys() == ref.keys() and all(row["matched"] for row in rows)
    return [
        report(name, ("pass" if passed else "fail") if matched else "non-comparable",
               population=len(cfg["universe"]), package_population=package["effective_background"],
               terms=len(observed), native_only=sorted(ref.keys() - observed.keys())),
        report(name + "_harmonized", "pass" if passed else "fail", rows=rows),
    ]


def compare_topgo(cfg, package):
    name = "topGO_classic_Fisher_matched_ontology"
    if package["status"] != "executed":
        return report(name, package["status"], reason=package["reason"])
    universe = set(package["effective_genes"])
    foreground = set(cfg["foreground"]) & universe
    rows = []
    for row in package["results"]:
        members = set(row["members"])
        expected = upper_tail(len(universe), len(foreground), len(members), len(members & foreground))
        rows.append({"term": row["id"], **error(row["p"], expected, relative=1e-8)})
    return report(name, "pass" if all(row["pass"] for row in rows) else "fail",
                  terms=len(rows), effective_population=len(universe), effective_foreground=len(foreground),
                  worst=max(rows, key=lambda row: row["absolute_error"], default=None))


def compare_walk(cfg, observed, expected, method):
    expected = expected or {}
    rows = details(observed["results"])
    failures, maximum = [], 0.0
    for term in sorted(rows.keys() & expected.keys()):
        row, ref = rows[term], expected[term]
        es = error(row["es"], ref["es"])
        counts = len(ref["members"]) == row["effective_size"] and len(cfg["ranking"]) == row["ranking_size"]
        edge = [gene["gene_id"] for gene in row["leading_edge"]] == ref["leading_edge"]
        maximum = max(maximum, es["absolute_error"])
        if not es["pass"] or not counts or not edge:
            failures.append({"term": term, "es": es, "counts": counts, "leading_edge": edge})
    return report(f"R_full_walk/{method}", "pass" if not failures and rows.keys() == expected.keys() else "fail",
                  terms=len(rows), expected_terms=len(expected), max_absolute_es=maximum, failures=failures,
                  unresolved=sum(row["log_p_value"] is None for row in rows.values()))


def rank_correlation(left, right):
    def ranks(values):
        ordered = sorted(range(len(values)), key=values.__getitem__)
        result = [0.0] * len(values)
        start = 0
        while start < len(ordered):
            end = start + 1
            while end < len(ordered) and values[ordered[start]] == values[ordered[end]]:
                end += 1
            for index in ordered[start:end]:
                result[index] = (start + end - 1) / 2
            start = end
        return result

    a, b = ranks(left), ranks(right)
    center = (len(a) - 1) / 2
    denominator = math.sqrt(sum((x - center)**2 for x in a) * sum((x - center)**2 for x in b))
    return sum((x - center) * (y - center) for x, y in zip(a, b)) / denominator if denominator else None


@cache
def finite_scores(weights, size):
    return tuple(finite_score(weights, selected) for selected in combinations(range(len(weights)), size))


def finite_score(weights, selected):
    """Compute a full integer running sum for exact small weight-0 and weight-1 nulls."""
    hit_total = sum(weights[i] for i in selected)
    if hit_total == 0:
        return finite_score((1,) * len(weights), selected)
    misses = len(weights) - len(selected)
    hits = set(selected)
    height = low = high = 0
    for i, weight in enumerate(weights):
        height += weight * misses if i in hits else -hit_total
        low, high = min(low, height), max(high, height)
    return Fraction((high if high > -low else low if high < -low else 0), misses * hit_total)


def exact_null(cfg):
    if cfg["weight"] not in (0, 1):
        return {}
    ranking = cfg["ranking"]
    ids = [gene for gene, _ in ranking]
    if len(ids) > 64:
        return {}
    positions = {gene: pos for pos, gene in enumerate(ids)}
    weight = [Fraction(abs(score)) for _, score in ranking]
    scale = math.lcm(*(v.denominator for v in weight)) if cfg["weight"] == 1 else 1
    weights = tuple(int(v * scale) if cfg["weight"] == 1 else 1 for v in weight)
    output = {}
    for term, genes in cfg["sets"].items():
        selected = tuple(sorted(positions[gene] for gene in set(genes) if gene in positions))
        size = len(selected)
        if not cfg["min_size"] <= size <= cfg["max_size"] or size >= len(ids):
            continue
        if math.comb(len(ids), size) > 20000:
            continue
        observed = finite_score(weights, selected)
        if observed == 0:
            continue
        scores = finite_scores(weights, size)
        signed = [abs(x) for x in scores if x * observed > 0]
        extreme = sum(x >= abs(observed) for x in signed)
        zeros = scores.count(0)
        output[term] = {
            "null_size": len(scores), "zero_scores": zeros, "strict_sign_denominator": len(signed),
            "inclusive_sign_denominator": len(signed) + zeros, "extreme": extreme,
            "native_p": extreme / len(signed), "fgsea_p": extreme / (len(signed) + zeros),
            "native_nes": float(abs(observed) * len(signed) / sum(signed)),
            "fgsea_nes": float(abs(observed) * (len(signed) + zeros) / sum(signed)),
        }
    return output


def harmonized_null(row, ref, exact, method, draws, nes_tolerance):
    # Compare each engine to its own signed null convention. The native budget and
    # the reference's inclusive sign fraction yield independent binomial deviations.
    engines = [
        ("native", row["p_value"], row["nes"], max(row["tail_samples"], 1)),
        ("fgsea", ref["p"], ref["nes"],
         max(1, round(draws * exact["inclusive_sign_denominator"] / exact["null_size"]))),
    ]
    expected = {}
    for name, p_value, nes, tail_draws in engines:
        p_exact = exact[f"{name}_p"]
        p_allowance = 4 * math.sqrt(p_exact * (1 - p_exact) / tail_draws) + 2 / tail_draws
        if method == "multilevel":
            p_allowance = max(p_allowance, 2 * min(p_value, p_exact))
        expected[name] = {
            "p": error(p_value, p_exact, p_allowance),
            "nes_magnitude": error(abs(nes), exact[f"{name}_nes"], nes_tolerance),
            "tail_draws": tail_draws,
        }
    return expected


def compare_fgsea(cfg, native, package, method, finite_null):
    name = f"fgsea_{method}"
    if package["status"] != "executed":
        return report(name, package["status"], reason=package["reason"])
    native = details(native["results"])
    tied = len({score for _, score in cfg["ranking"]}) < len(cfg["ranking"])
    rows, failures, harmonized = [], [], []
    for run in package["runs"]:
        expected = details(run[method])
        if native.keys() != expected.keys():
            failures.append({"family_mismatch": sorted(native.keys() ^ expected.keys())})
        for term in sorted(native.keys() & expected.keys()):
            row, ref = native[term], expected[term]
            es = error(row["es"], ref["es"])
            size = row["effective_size"] == ref["size"]
            edge = [gene["gene_id"] for gene in row["leading_edge"]] == ref["leading_edge"]
            comparable = es["pass"] and size and edge
            native_underflow = row["p_value"] is None and row["log_p_value"] is not None
            resolved = all(x is not None for x in (row["p_value"], ref["p"], row["nes"], ref["nes"]))
            value = {"term": term, "seed": run["seed"] if method == "simple" else run["multilevel_seed"],
                     "comparable": comparable, "resolved": resolved, "es": es, "size": size,
                     "leading_edge": edge, "native_p": row["p_value"], "reference_p": ref["p"],
                     "reference_log2err": ref["log2err"], "native_tail_draws": row["tail_samples"],
                     "native_log_p": row["log_p_value"], "native_underflow": native_underflow,
                     "native_route": row["inference_route"], "native_outcome": row["computation_outcome"],
                     "screen_extremes": row.get("screen_extreme_samples"),
                     "native_extremes": row["extreme_samples"], "native_log_se": row["log_monte_carlo_se"]}
            if not comparable and (not tied or not size):
                failures.append(value)
            if comparable and resolved:
                pa, pb = row["p_value"], ref["p"]
                if method == "simple":
                    native_draws = max(1, row["tail_samples"])
                    reference_draws = max(1, round((ref["conditional_extremes"] + 1) / pb) - 1) if pb else 1
                    combined = (pa * native_draws + pb * reference_draws) / (native_draws + reference_draws)
                    sigma = math.sqrt(max(0, combined * (1 - combined)) * (1 / native_draws + 1 / reference_draws))
                    tolerance = 4 * sigma + 2 / min(native_draws, reference_draws)
                else:
                    # A stochastic diagnostic declared before observing these estimates.
                    tolerance = 2 * min(pa, pb)
                nes_tolerance = 0.08 * math.sqrt(20000 / cfg["permutations"])
                p_error = error(pa, pb, tolerance)
                nes_error = error(row["nes"], ref["nes"], nes_tolerance)
                value.update(p=p_error, nes=nes_error, p_tolerance=tolerance, nes_tolerance=nes_tolerance,
                             significant_match=(row["adjusted_p"] <= 0.05) == (ref["adjusted_p"] <= 0.05))
                discrepancy = not p_error["pass"] or not nes_error["pass"]
                exact = finite_null.get(term)
                if exact and exact["zero_scores"]:
                    diagnostic = harmonized_null(row, ref, exact, method, cfg["permutations"], nes_tolerance)
                    passed = all(record["p"]["pass"] and record["nes_magnitude"]["pass"]
                                 for record in diagnostic.values())
                    harmonized.append({"term": term, "seed": value["seed"], "exact": exact,
                                       "engine_comparisons": diagnostic, "pass": passed})
                    value["comparable_p_and_nes"] = False
                    value["reason"] = "exact null contains balanced scores; engines condition on different sign sets"
                elif discrepancy:
                    failures.append(value)
            rows.append(value)
    compared = [row for row in rows if "p" in row]
    by_seed = {seed: [row for row in compared if row["seed"] == seed]
               for seed in sorted({row["seed"] for row in compared})}
    correlations = {
        str(seed): rank_correlation([row["native_p"] for row in terms], [row["reference_p"] for row in terms])
        for seed, terms in by_seed.items()
    }
    status = "fail" if failures else (
        "pass" if any(row.get("comparable_p_and_nes", True) for row in compared) else "non-comparable"
    )
    native_comparison = report(name, status, compared=len(compared),
                               unresolved=sum(not row["resolved"] and not row["native_underflow"]
                                              for row in rows),
                               native_underflow=sum(row["native_underflow"] for row in rows),
                               significant_matches=sum(row["significant_match"] for row in compared),
                               p_rank_correlations=correlations, rows=rows, failures=failures)
    if not harmonized:
        return [native_comparison]
    return [native_comparison, report(name + "_harmonized_exact_null",
                                     "pass" if all(row["pass"] for row in harmonized) else "fail",
                                     rows=harmonized)]


def compare_rare(cfg, native, package):
    n, k = len(cfg["ranking"]), len(cfg["sets"]["top"])
    positive = 0
    for selected in combinations(range(n), k):
        hits = set(selected)
        walk = low = high = 0
        for position in range(n):
            walk += n - k if position in hits else -k
            low, high = min(low, walk), max(high, walk)
        positive += high > -low
    exact = 1 / positive
    probabilities = {"native": native["results"][0]["p_value"]}
    probabilities.update({
        f"fgsea/{run['multilevel_seed']}": run["multilevel"][0]["p"] for run in package.get("runs", [])
    })
    passed = all(value is not None and 1 / 3 <= value / exact <= 3 for value in probabilities.values())
    return report("exact_rare_positive_tail", "pass" if passed else "fail",
                  exact_p=exact, sign_conditioned_denominator=positive, estimates=probabilities)


def audit_broad(path, native):
    # An explicitly mapped, matching external export. Keep the report diagnostic.
    with path.open(newline="", encoding="utf-8") as stream:
        rows = details(list(csv.DictReader(stream, delimiter="\t")))
    own = details(native["results"])
    common = sorted(rows.keys() & own.keys())
    differences = [
        {"id": term, "es": error(own[term]["es"], float(rows[term]["es"])),
         "nes_difference": abs(own[term]["nes"] - float(rows[term]["nes"]))
         if own[term]["nes"] is not None else None}
        for term in common
    ]
    return report("Broad_export", "non-comparable", matched_ids=len(common),
                  missing_terms=sorted(rows.keys() ^ own.keys()), rows=differences,
                  reason="tabular export does not establish projection, null or family identity")


def scenarios(args):
    settings = {"min_size": args.min_size, "max_size": args.max_size, "weight": args.weight,
                "permutations": args.permutations}
    if args.gmt:
        sets = read_gmt(args.gmt)
        request = {}
        if args.foreground:
            request["ora"] = dict(
                settings, sets=sets, foreground=read_genes(args.foreground),
                universe=read_genes(args.universe)
            )
        if args.ranking:
            rows = read_tsv(args.ranking)
            if rows and rows[0] == ["gene_id", "score"]:
                rows.pop(0)
            request["gsea"] = dict(settings, sets=sets, ranking=[[gene, float(score)] for gene, score in rows])
        return {"matched_inputs": request}
    fixture = read_json(FIXTURE)
    mixed = {method: dict(settings, sets=fixture["sets"], min_size=2, max_size=8) for method in ("ora", "gsea")}
    mixed["ora"].update({key: fixture[key] for key in ("universe", "foreground", "go_annotations")})
    mixed["gsea"]["ranking"] = fixture["ranking"]
    rare = fixture["rare"]
    universe = [f"g{i:04d}" for i in range(rare["ora_population"])]
    foreground = universe[:rare["ora_draw_size"]]
    ranking = [[f"g{i:04d}", rare["ranking_size"] / 2 - i] for i in range(rare["ranking_size"])]
    gsets = {"top": [gene for gene, _ in ranking[:rare["set_size"]]]}
    fixed_weighted = fixture["weighted"]
    weighted_rank = [[f"w{i:03d}", (fixed_weighted["ranks"] - 2 * i) / 9]
                     for i in range(fixed_weighted["ranks"])]
    weighted_sets = {term: [weighted_rank[i][0] for i in indices]
                     for term, indices in fixed_weighted["positions"].items()}
    return {
        "mixed": mixed,
        "weighted": {
            "gsea": dict(settings, ranking=weighted_rank, sets=weighted_sets,
                         min_size=1, max_size=len(weighted_rank) - 1)
        },
        "rare": {
            "ora": dict(settings, universe=universe, foreground=foreground,
                        sets={"rare_upper": foreground, "rare_lower": universe[len(foreground):],
                              "central": universe[::2]}, min_size=1, max_size=len(universe)),
            "gsea": dict(settings, ranking=ranking, sets=gsets, weight=0, min_size=1, max_size=len(ranking) - 1),
        },
    }


def prepare(request, work):
    if ora := request.get("ora"):
        if not set(ora["foreground"]) <= set(ora["universe"]):
            raise ValueError("foreground contains genes outside the declared background")
        write_tsv(work / "background.tsv", ((gene,) for gene in ora["universe"]))
        write_tsv(work / "foreground.tsv", ((gene,) for gene in ora["foreground"]))
    if gsea := request.get("gsea"):
        ranked = gsea["ranking"]
        if len(ranked) < 2 or len({gene for gene, _ in ranked}) != len(ranked) or any(
            not gene or not math.isfinite(score) for gene, score in ranked
        ):
            raise ValueError("ranking requires at least two unique IDs with finite scores")
        ranked.sort(key=lambda item: (-item[1], item[0]))
        write_tsv(work / "ranking.rnk", ranked)
        write_tsv(work / "ranking-universe.tsv", ((gene,) for gene, _ in ranked))


def rerun_harmonized_ora(binary, work, name, original, package, compare_adjusted, log):
    if package["status"] != "executed":
        return None
    genes = set(package["effective_genes"])
    foreground = genes.intersection(original["foreground"])
    rows = details(package["results"])
    memberships = {term: genes.intersection(row["members"]) for term, row in rows.items()}
    if not rows or not foreground:
        return report(name + "_matched_native", "non-comparable", reason="empty comparability projection")
    db = work / f"{name}.kenrich"
    gmt = work / f"{name}.gmt"
    background_file = work / f"{name}-background.tsv"
    foreground_file = work / f"{name}-foreground.tsv"
    write_tsv(background_file, ((gene,) for gene in sorted(genes)))
    write_tsv(foreground_file, ((gene,) for gene in sorted(foreground)))
    write_tsv(gmt, ([term, "Reference package projection", *sorted(members)]
                    for term, members in memberships.items()))
    run_command([binary, "db", "build", "--species", "Reference validation", "--taxonomy-id", 9606,
                 "--gmt", gmt, "--genes", background_file, "--resource-release", "references-v1",
                 "--output", db], work, f"{name}-database", log)
    native = json.loads(run_command(
        [binary, "ora", "--db", db, "--universe", background_file, "--genes", foreground_file,
         "--min-size", 1, "--max-size", len(genes), "--adjust", "bh"], work, f"{name}-native", log
    ))
    output = details(native["results"])
    checks = []
    for term, row in output.items():
        if term not in rows:
            continue
        expected = rows[term]
        matching_members = memberships[term].intersection(foreground)
        matched = (row["population"] == len(genes) and row["foreground"] == len(foreground)
                   and row["effective_size"] == len(memberships[term])
                   and row["family_size"] == len(rows) and set(row["genes"]) == matching_members)
        comparison = error(row["p_value"], expected["p"], relative=1e-8)
        if compare_adjusted:
            comparison["adjusted"] = error(row["adjusted_p"], expected["adjusted_p"], relative=1e-8)
        comparison.update(term=term, counts_and_support=matched)
        checks.append(comparison)
    passed = output.keys() == rows.keys() and all(
        check["counts_and_support"] and check["pass"] and check.get("adjusted", {}).get("pass", True)
        for check in checks
    )
    return report(name + "_matched_native", "pass" if passed else "fail",
                  terms=len(output), expected_terms=len(rows), rows=checks)


def audit_request(args, name, request, log):
    work = args.work / name
    work.mkdir()
    prepare(request, work)
    request["seeds"] = list(SEEDS)
    if "gsea" in request:
        cfg = request["gsea"]
        cfg["fgsea_sample_size"] = 1001 if args.high_precision else 101
        cfg["multilevel_permutations"] = max(cfg["permutations"], 20000) if args.high_precision else cfg["permutations"]
    write_json(work / "request.json", request)
    try:
        run_command([args.rscript, "--vanilla", HERE / "reference.R", work / "request.json",
                     work / "reference.json"], work, "r", log)
    except FileNotFoundError:
        return {"results": [report("Rscript", "unavailable", reason=f"{args.rscript} is missing")]}
    ref = read_json(work / "reference.json")
    comparisons, audits = [], {}
    for method in ("ora", "gsea"):
        if method not in request:
            continue
        cfg = request[method]
        db = args.db or work / f"{method}.kenrich"
        universe = work / ("background.tsv" if method == "ora" else "ranking-universe.tsv")
        if not args.db:
            gmt = work / f"{method}.gmt"
            write_tsv(gmt, ([term, "Reference validation", *genes] for term, genes in cfg["sets"].items()))
            run_command([args.binary, "db", "build", "--species", "Reference validation", "--taxonomy-id",
                         "9606", "--gmt", gmt, "--genes", universe, "--resource-release", "references-v1",
                         "--output", db], work, f"{method}-database", log)
        common = ["--db", db, "--universe", universe, "--min-size", cfg["min_size"], "--max-size", cfg["max_size"]]
        genes = set(cfg["universe"]) if method == "ora" else {gene for gene, _ in cfg["ranking"]}
        projected = {term: sorted(genes.intersection(members)) for term, members in cfg["sets"].items()}
        def eligible(sets):
            return {
                term: members for term, members in sets.items()
                if cfg["min_size"] <= len(members) <= cfg["max_size"] and
                (method == "ora" or len(members) < len(genes))
            }
        export = json.loads(run_command([args.binary, "db", "export", db], work,
                                       f"{method}-database-export", log))
        database_projection = {
            term: sorted(genes.intersection(row["genes"]))
            for term, row in details(export["sets"]).items()
        }
        expected = eligible(projected)
        native_projection = eligible(database_projection)
        mismatches = sorted(term for term in expected.keys() | native_projection.keys()
                            if expected.get(term) != native_projection.get(term))
        comparisons.append(report(f"{method}_tested_projection", "fail" if mismatches else "pass",
                                  eligible_sets=len(expected), mismatch_ids=mismatches))
        if mismatches:
            continue
        write_json(work / f"{method}-projections.json", projected)
        audits[method] = {
            "input_sha256": {
                p.name: digest(p) for p in work.iterdir() if p.suffix in (".tsv", ".rnk", ".gmt", ".kenrich")
            },
            "database_sha256": digest(db), "population": len(genes), "eligible_terms": len(expected),
            "unannotated": len(genes - {gene for members in projected.values() for gene in members}),
            "out_of_background_memberships": sum(len(cfg["sets"][term]) - len(members)
                                                 for term, members in projected.items()),
            "min_size": cfg["min_size"], "max_size": cfg["max_size"],
        }
        if method == "ora":
            audits["ora"].update(tails=ALTERNATIVES, adjust=ADJUSTMENTS, include_zero_overlap=True,
                                 universe="complete explicit background including unannotated genes")
            for alt in ALTERNATIVES:
                for adjust in ADJUSTMENTS:
                    output = run_command([args.binary, "ora", *common, "--genes", work / "foreground.tsv",
                                          "--alternative", alt, "--adjust", adjust],
                                         work, f"ora-{alt}-{adjust}", log)
                    comparisons.append(compare_ora(json.loads(output), ref["ora"]["base"][alt], adjust,
                                                   alt, args.corrupt_expected and name == "mixed"))
            comparisons += compare_cluster_profiler(cfg, ref["ora"]["base"]["greater"], ref["ora"]["clusterProfiler"])
            comparisons.append(compare_topgo(cfg, ref["ora"]["topGO"]))
            for package, compare_adjusted in (("clusterProfiler", True), ("topGO", False)):
                matched = rerun_harmonized_ora(args.binary, work, package, cfg,
                                             ref["ora"][package], compare_adjusted, log)
                if matched is not None:
                    comparisons.append(matched)
        else:
            audits["gsea"].update(
                order="descending signed score, canonical gene ID for ties",
                raw_score="signed weighted running-sum excursion",
                null="competitive uniform size-matched sets with sign-conditioned probabilities",
                normalization="same-sign mean absolute null ES", rank_sha256=digest(work / "ranking.rnk"),
                weight=cfg["weight"], permutations=cfg["permutations"], native_seed=42,
                multilevel_permutations=cfg["multilevel_permutations"],
                fgsea_sample_size=cfg["fgsea_sample_size"], high_precision=args.high_precision,
                fgsea_seeds=SEEDS, fgsea_multilevel_seeds=[seed + 104729 for seed in SEEDS],
            )
            finite_null = exact_null(cfg)
            for inferred in ("simple", "multilevel"):
                run_cfg = dict(cfg)
                extra = []
                if inferred == "multilevel" and args.high_precision:
                    run_cfg["permutations"] = cfg["multilevel_permutations"]
                    extra = ["--multilevel-particles", "1024", "--multilevel-replicates", "16",
                             "--multilevel-max-evaluations", "10000000"]
                output = run_command([args.binary, f"gsea-{inferred}", *common, "--ranking",
                                      work / "ranking.rnk", "--weight", cfg["weight"], "--seed", 42,
                                      "--permutations", run_cfg["permutations"], *extra], work, f"gsea-{inferred}", log)
                observed = json.loads(output)
                comparisons.append(compare_walk(cfg, observed, ref["gsea"]["walk"], inferred))
                comparisons.extend(compare_fgsea(run_cfg, observed, ref["gsea"]["fgsea"], inferred, finite_null))
                if inferred == "multilevel" and name == "rare":
                    comparisons.append(compare_rare(cfg, observed, ref["gsea"]["fgsea"]))
                if inferred == "simple" and args.broad_export:
                    comparisons.append(audit_broad(args.broad_export, observed))
    return {"results": comparisons, "audit": audits, "packages": ref["versions"],
            "r_version": ref["r_version"], "rng": ref["rng"], "session_info": ref["session_info"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True, help="fresh output directory")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--high-precision", action="store_true",
                        help="Additional higher-budget multilevel study with identical seeds and tolerances")
    parser.add_argument("--strict", action="store_true", help="fail on unavailable comparators")
    parser.add_argument("--corrupt-expected", action="store_true", help="negative control on synthetic expectations")
    parser.add_argument("--gmt", type=Path)
    parser.add_argument("--db", type=Path, help="optional matching KENRICH database with canonical GMT IDs")
    parser.add_argument("--ranking", type=Path)
    parser.add_argument("--foreground", type=Path)
    parser.add_argument("--universe", type=Path)
    parser.add_argument("--min-size", type=int, default=1)
    parser.add_argument("--max-size", type=int, default=500)
    parser.add_argument("--weight", type=float, default=1)
    parser.add_argument("--permutations", type=int, default=20000)
    parser.add_argument("--broad-export", type=Path, help="optional normalized TSV with id/es/nes columns")
    args = parser.parse_args()
    if bool(args.foreground) != bool(args.universe):
        parser.error("--foreground and --universe are required together")
    if bool(args.gmt) != bool(args.foreground or args.ranking) or (args.db and not args.gmt):
        parser.error("provide --gmt with --ranking and/or --foreground plus --universe")
    if args.corrupt_expected and args.gmt:
        parser.error("the negative control requires the synthetic fixture")
    if not 1 <= args.min_size <= args.max_size or args.permutations < 1000 or args.weight < 0:
        parser.error("provide valid set sizes, at least 1000 permutations and nonnegative weight")
    args.work, args.binary = args.work.resolve(), args.binary.resolve()
    args.work.mkdir()
    log, results = [], {}
    failed = False
    for name, request in scenarios(args).items():
        try:
            results[name] = audit_request(args, name, request, log)
        except (ValueError, RuntimeError, OSError, subprocess.TimeoutExpired) as exc:
            failed = True
            results[name] = {"results": [report("execution", "fail", reason=str(exc))]}
    totals = dict.fromkeys(("pass", "fail", "non-comparable", "unavailable"), 0)
    for scenario in results.values():
        for record in scenario["results"]:
            totals[record["status"]] += 1
    sources = [args.binary, HERE / "run.py", HERE / "reference.R"]
    sources += [path for path in (args.gmt, args.ranking, args.foreground, args.universe, args.broad_export) if path]
    if not args.gmt:
        sources.append(FIXTURE)
    provenance = {
        "schema": "kira.enrichment.references/1", "platform": platform.platform(),
        "python": platform.python_version(), "strict": args.strict, "totals": totals,
        "scenario_results": results, "commands": log, "inputs_sha256": {str(p): digest(p) for p in sources},
    }
    write_json(args.work / "comparison.json", provenance)
    print(json.dumps(totals))
    return int(failed or totals["fail"] > 0 or (args.strict and totals["unavailable"] > 0))


if __name__ == "__main__":
    raise SystemExit(main())
