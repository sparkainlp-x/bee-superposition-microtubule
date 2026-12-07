# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the lab claims: every verdict follows from its numbers,
and the verdicts are the preregistered ones (PREREG.md)."""
import math
import unittest

from bee_superposition_microtubule import lab


def _by_id(results):
    return {r["id"]: r for r in results}


class LabTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = lab.evaluate_all()
        cls.by_id = _by_id(cls.results)
        cls.repeat = lab.repeat_headline()

    def test_all_seven_claims_present(self):
        self.assertEqual(len(self.results), 7)
        self.assertEqual([r["id"] for r in self.results],
                         ["(1)", "(2)", "(3)", "(4)", "(5)", "(6)", "(7)"])

    def test_claim_1_geometry_pass(self):
        r = self.by_id["(1)"]
        self.assertEqual(r["verdict"],
                         "PASS" if all(r["checks"].values()) else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertAlmostEqual(r["perimeters"]["hexagon"], 3.7224, places=4)

    def test_claim_2_turn_cost_pass(self):
        r = self.by_id["(2)"]
        expect = (abs(r["slope"] - r["expected_slope"]) <= r["bar_slope_tol"]
                  and r["r2"] >= r["bar_r2"])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertAlmostEqual(r["slope"], math.log(0.8), delta=0.05)

    def test_claim_3_visibility_pass(self):
        r = self.by_id["(3)"]
        expect = r["gap"] >= r["bar_gap"] and r["falling_dm0_to_3"]
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # The phase wrap: V rises again at dm 4-5 (measured, not claimed).
        curve = r["curve_dm0_to_5"]
        self.assertGreater(curve[4], curve[3])
        self.assertGreater(curve[5], curve[4])

    def test_claim_4_decoherence_pass(self):
        r = self.by_id["(4)"]
        expect = r["falling"] and r["v_sigma_0.5"] <= r["bar_v05"]
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertLess(r["v_sigma_0.5"], 0.85)

    def test_claim_5_microtubule_pass(self):
        r = self.by_id["(5)"]
        expect = r["ratio"] >= r["bar_ratio"] and r["gap"] >= r["bar_gap"]
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertGreaterEqual(r["ratio"], 2.0)

    def test_claim_6_parallel_pass(self):
        r = self.by_id["(6)"]
        expect = r["increasing"] and r["v_ok"] and r["ratio_ok"]
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(all(v <= 1.0 + 1e-12 for v in r["visibilities"]))

    def test_claim_7_null_pass(self):
        r = self.by_id["(7)"]
        expect = (r["mean_null_v"] < r["bar_null_v"]
                  and r["bar_shuffle"][0] <= r["shuffled_ratio"]
                  <= r["bar_shuffle"][1])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")

    def test_decoherence_sweep_baseline_is_point_estimate(self):
        # Sweep-wiring check: at sigma = 0 the sweep must equal the
        # point estimate V = 1.0 (straight + straight, no noise).
        sweep = lab._decoherence_means([0.0])
        self.assertAlmostEqual(sweep["mean_v"][0], 1.0, places=12)

    def test_second_seed_repeat_passes(self):
        rv = self.repeat["visibility"]
        rd = self.repeat["decoherence"]
        self.assertEqual(rv["verdict"], "PASS")
        self.assertEqual(rd["verdict"], "PASS")
        # Mean and spread against the frozen-seed run.
        frozen_gap = self.by_id["(3)"]["gap"]
        self.assertAlmostEqual(rv["gap"], frozen_gap, delta=0.05)
        frozen_v05 = self.by_id["(4)"]["v_sigma_0.5"]
        self.assertAlmostEqual(rd["v_sigma_0.5"], frozen_v05, delta=0.05)

    def test_report_counts_passes(self):
        text = lab.report(self.results, repeat=self.repeat)
        n_pass = sum(1 for r in self.results if r["verdict"] == "PASS")
        self.assertIn(f"{n_pass}/7 claims pass", text)


if __name__ == "__main__":
    unittest.main()
