"""Negative controls for the preregistered multilevel checks."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from audit_gsea_calibration import (
    CONFIRMATION, PLAN, RESIDUAL, check_plan, distribution, events, holm, joint, load_plan,
    paired, tests as diagnostic_tests,
)
from check_gsea_directions import missed
from summarize_gsea_audit import ARCHIVE, check_followup, paired_suite, read
from summarize_gsea_intervals import STARTS, gate, index


class CalibrationAudit(unittest.TestCase):
    def test_score_and_wilson_agree_at_both_edges(self):
        for n, low, high in ((128, 117, 126), (2048, 1927, 1964), (4096, 3864, 3918),
                             (8192, 7744, 7821), (16384, 15511, 15619)):
            self.assertEqual(distribution(n)["allowed"], [low, high])
            for k in (low - 1, low, high, high + 1):
                result = events(np.where(np.arange(n) < k, 0, 1))
                self.assertEqual(result["passed"], low <= k <= high)
                self.assertEqual(result["passed"], gate(k, n))
        self.assertAlmostEqual(distribution(128)["miss_probability"], .03805377591055904)

    def test_balanced_coverage_can_hide_directional_failure(self):
        v = np.zeros(2048)
        v[:102] = -1
        result = diagnostic_tests(v, np.linspace(-1., 1., len(v)))
        self.assertTrue(events(v)["passed"])
        self.assertGreater(result["covered"]["p"], .95)
        for key in ("entirely_above", "entirely_below"):
            self.assertLess(result[key]["p"], .05 / 24)

    def test_step_down_adjustment_with_ties(self):
        np.testing.assert_allclose(holm([.2, .01, .03, .01, .8]), [.4, .05, .09, .05, .8])

    def test_shared_streams_are_paired(self):
        v = np.array([1, 0, 1, -1, 0, 0])
        w = np.array([1, 0, 0, 0, 0, 0])
        self.assertEqual(paired(v, w)["mcnemar_exact_p"], .5)
        self.assertEqual(paired(v, v)["mcnemar_exact_p"], 1.)
        self.assertEqual(joint(np.array([v]), np.array([w])),
                         joint(np.array([v, v]), np.array([w, w])))

    def test_changed_evaluations_or_missing_eligible_row_invalidates_pair(self):
        old = read(ARCHIVE)["holdouts"][0]
        new = read(ARCHIVE)["holdouts"][0]
        self.assertEqual(paired_suite(old, new, STARTS[0])["eligible"], 78)
        row = next(r for r in index(new).values() if r["multilevel_resolved"] == 128)
        row["evaluations"] = None
        with self.assertRaises(AssertionError):
            paired_suite(old, new, STARTS[0])
        new = read(ARCHIVE)["holdouts"][0]
        new["routes"]["isolated_more_replicates"].pop()
        with self.assertRaises(AssertionError):
            paired_suite(old, new, STARTS[0])

    def test_tied_targets_cannot_be_dropped(self):
        for phase in (PLAN, CONFIRMATION, RESIDUAL):
            plan = load_plan(phase)
            check_plan(plan, phase)
            plan["cases"][-1][1].pop()
            with self.assertRaises(AssertionError):
                check_plan(plan, phase)

    def test_new_persistent_miss_needs_an_independent_followup(self):
        ids = dict(binary_sha256="binary", diagnostic_sha256="diagnostic")
        directions = [dict(study="study", term="term", replicates=8, fixed=False,
                           before=None, after=dict(holds_preregistered_coverage_criterion=False))]
        with self.assertRaises(AssertionError):
            check_followup(dict(**ids, cases=[], passed=True), directions, dict(followup=ids))

    def test_success_does_not_remove_historical_followups(self):
        with TemporaryDirectory() as directory:
            work = Path(directory)
            for start in STARTS:
                suite = dict(seed_range_inclusive=[start, start + 127],
                             route_specific_gate=dict(failed=[]))
                (work / f"holdout-{start}.json").write_text(json.dumps(suite))
            (work / "followup.json").write_text(json.dumps(dict(start_seed=300000, count=2048, cases=[])))
            self.assertEqual(len(missed(work)), 7)
            suite["route_specific_gate"]["failed"] = [
                ["positive_skew", route, "Weak"] for route in ("adaptive", "isolated_varying_pilot")]
            (work / f"holdout-{start}.json").write_text(json.dumps(suite))
            self.assertEqual(len(missed(work)), 8)
            self.assertIn(("positive_skew", "Weak", 8, False), missed(work))


if __name__ == "__main__":
    unittest.main()
