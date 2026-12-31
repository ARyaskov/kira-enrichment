#!/usr/bin/env python3
"""Reduce the full validation reports without losing failed or unresolved checks."""

import argparse
from collections import Counter
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def select(data, *keys):
    return {key: data[key] for key in keys}


def holdout(report):
    result = select(report, "binary_sha256", "diagnostic_binary_sha256", "seed_range_inclusive",
                    "route_specific_gate", "wall_seconds", "coverage_criterion", "platform")
    result["routes"] = {}
    for name, study in report["studies"].items():
        for route, data in study["routes"].items():
            rows = result["routes"].setdefault(route, [])
            for term, row in data["terms"].items():
                truth = study["oracle"][term]
                item = dict(study=name, term=term, exact_tail=truth["exact_tail"],
                            **select(row, "attempts", "multilevel_routed", "multilevel_resolved",
                                     "resolved", "computation_outcomes"))
                interval = row.get("intervals", {}).get("route_specific")
                if interval:
                    item.update(**select(interval, "covered", "coverage", "coverage_wilson",
                                         "median_probability_width", "holds_preregistered_coverage_criterion"),
                                **row["multilevel_quality"],
                                alternatives_covered={k: v["covered"] for k, v in row["intervals"].items()
                                                      if k != "route_specific"})
                rows.append(item)
    assert sum(map(len, result["routes"].values())) == 4 * 23
    gate = result["route_specific_gate"]
    eligible = [x for group in result["routes"].values() for x in group if x["multilevel_resolved"] >= 100]
    assert len(eligible) == gate["tested"]
    assert sum(not x["holds_preregistered_coverage_criterion"] for x in eligible) == len(gate["failed"])
    return result


def pbmc(root):
    full = read(root / "pbmc3k.json")
    result = select(full, "binary_sha256", "versions", "resources", "high_precision", "repeat_identical")
    assert len(full["references"]) == 9
    result["totals"] = {key: sum(v[key] for v in full["references"].values())
                        for key in ("pass", "fail", "unavailable", "non-comparable")}
    result["stages"] = [select(x, "stage", "seconds", "exit", "peak_rss_bytes") for x in full["stages"]]
    result["contrasts"] = {}
    for contrast, counts in full["references"].items():
        raw = read(root / f"ref-{contrast}" / "comparison.json")
        assert raw["strict"] and raw["totals"] == counts
        ref = raw["scenario_results"]["matched_inputs"]
        audit = ref["audit"]["gsea"]
        result["packages"] = ref["packages"]
        result["R"] = ref["r_version"]
        result["settings"] = select(audit, "native_seed", "fgsea_multilevel_seeds", "permutations",
                                    "multilevel_permutations", "fgsea_sample_size")
        record = dict(totals=counts, rank_sha256=audit["rank_sha256"])
        for test in ref["results"]:
            if test["comparison"] not in ("fgsea_simple", "fgsea_multilevel"):
                continue
            row = select(test, "status", "compared", "significant_matches", "unresolved",
                         "native_underflow", "p_rank_correlations", "failures")
            row["total"] = len(test["rows"])
            row["unresolved_rows"] = [select(r, "term", "seed", "native_outcome") for r in test["rows"]
                                      if not r["resolved"]]
            if test["comparison"] == "fgsea_multilevel":
                targets = {"c000001": "Naive_CD4_T_cells", "c000002": "CD8_T_cells",
                           "c000003": "FCGR3A-positive_monocytes", "c000007": "B_cells",
                           "c000009": "Naive_CD4_T_cells"}
                row["audited_tail"] = [
                    select(r, "seed", "term", "native_p", "reference_p", "reference_log2err",
                           "native_log_se", "native_route", "native_outcome", "native_tail_draws",
                           "screen_extremes", "native_extremes", "size", "leading_edge", "es")
                    for r in test["rows"] if r["term"] == targets.get(contrast)]
            record[test["comparison"]] = row
        result["contrasts"][contrast] = record
    for method in ("fgsea_simple", "fgsea_multilevel"):
        total = Counter()
        for record in result["contrasts"].values():
            total.update(select(record[method], "compared", "significant_matches", "unresolved", "total"))
        result[method] = total
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    calibration = dict(holdouts=[holdout(read(args.work / f"holdout-{n}.json")) for n in (100000, 200000)],
                       baseline=read(args.work / "baseline.json"), families=read(args.work / "fdr.json"),
                       followup=read(args.work / "followup.json"))
    extra = args.work / "holdout-600000.json"
    if extra.exists():
        calibration["holdouts"].append(holdout(read(extra)))
    for study in calibration["holdouts"]:
        assert study["diagnostic_binary_sha256"] == calibration["followup"]["diagnostic_sha256"]
    checks = {name: pbmc(args.work / name) for name in ("pbmc", "pbmc-precise")}
    a, b = checks.values()
    digest = a["binary_sha256"]["kira-enrichment"]
    for entry in (*calibration["holdouts"], calibration["families"], calibration["followup"]):
        assert entry["binary_sha256"] == digest, "mixed enrichment executables"
    metrics = args.work / "measurements.json"
    if metrics.exists():
        calibration["process_measurements"] = read(metrics)
    assert not a["high_precision"] and b["high_precision"]
    assert a["resources"] == b["resources"] and a["binary_sha256"] == b["binary_sha256"]
    assert a["settings"]["fgsea_multilevel_seeds"] == b["settings"]["fgsea_multilevel_seeds"]
    assert {k: v["rank_sha256"] for k, v in a["contrasts"].items()} == {
        k: v["rank_sha256"] for k, v in b["contrasts"].items()}
    bounds = args.work / "gate-bounds.json"
    if bounds.exists():
        checks["deterministic_bounds"] = read(bounds)
        for case in checks["deterministic_bounds"]["cases"]:
            rows = a["contrasts"][case["contrast"]]["fgsea_multilevel"]["audited_tail"]
            assert {str(r["seed"]): r["reference_p"] for r in rows} == case["reference"]
            assert all(r["native_p"] == case["native"] and r["term"] == case["term"] for r in rows)
    checks["sensitivity"] = [read(args.work / f"sensitivity-{n}.json") for n in (400000, 500000)]
    for report in checks["sensitivity"]:
        assert report["binary_sha256"] == a["binary_sha256"]["kira-enrichment"]
    for label, data in (("gsea", calibration), ("pbmc", checks)):
        path = args.output / f"{label}-recheck.json"
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
