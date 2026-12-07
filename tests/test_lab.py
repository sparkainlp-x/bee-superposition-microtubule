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

    def test_all_eighteen_claims_present(self):
        self.assertEqual(len(self.results), 18)
        self.assertEqual([r["id"] for r in self.results],
                         ["(1)", "(2)", "(3)", "(4)", "(5)", "(6)", "(7)",
                          "(8)", "(9)", "(10)", "(11)", "(12)", "(13)",
                          "(14)", "(15)", "(16)", "(17)", "(18)"])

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

    def test_claim_8_square_geometry_pass(self):
        r = self.by_id["(8)"]
        self.assertEqual(r["verdict"],
                         "PASS" if all(r["checks"].values()) else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertAlmostEqual(r["perimeter_square"], 4.0000, places=4)

    def test_claim_9_square_turn_cost_pass(self):
        r = self.by_id["(9)"]
        expect = (abs(r["slope"] - r["expected_slope"]) <= r["bar_slope_tol"]
                  and r["r2"] >= r["bar_r2"])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertAlmostEqual(r["slope"], math.log(0.8), delta=0.05)

    def test_claim_10_square_visibility_pass(self):
        r = self.by_id["(10)"]
        expect = (r["falling_dm0_to_2"] and r["rising_dm2_to_4"]
                  and r["v_dm2"] <= r["bar_v2_max"]
                  and r["v_dm2"] <= r["curve_dm0_to_4"][1] - r["bar_v2_margin"]
                  and r["v_dm2"] <= r["curve_dm0_to_4"][3] - r["bar_v2_margin"]
                  and abs(r["curve_dm0_to_4"][4] - 1.0) <= r["bar_return_tol"])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # The minimum is at dm = 2 and the return at dm = 4.
        curve = r["curve_dm0_to_4"]
        self.assertEqual(min(range(len(curve)), key=lambda i: curve[i]), 2)

    def test_claim_11_lattice_comparison_pass(self):
        r = self.by_id["(11)"]
        expect = (r["argmin_square"] == 2 and r["argmin_honeycomb"] == 3
                  and abs(r["v_square_return_dm4"] - 1.0)
                  <= r["bar_return_tol"]
                  and abs(r["v_honeycomb_return_dm6"] - 1.0)
                  <= r["bar_return_tol"])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # The wrap moved with the lattice angle: 2/4, not 3/6.
        self.assertNotEqual(r["argmin_square"], r["argmin_honeycomb"])

    def test_claim_12_square_decoherence_pass(self):
        r = self.by_id["(12)"]
        means = r["sweep"]["mean_v"]
        expect = (r["v_sigma_0.5"] <= r["bar_v05"]
                  and r["v_sigma_0.5"] <= r["v_sigma_0"] - r["bar_drop"]
                  and means[2] < r["v_sigma_0"]
                  and r["bar_plateau"][0] <= r["v_sigma_1.0"]
                  <= r["bar_plateau"][1])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # The plateau: V(1.0) is not below V(0.5) by much -- the model
        # predicts a plateau near 0.64, not a fall to zero.
        self.assertLess(abs(r["v_sigma_1.0"] - r["v_sigma_0.5"]), 0.1)

    def test_claim_13_square_null_pass(self):
        r = self.by_id["(13)"]
        expect = (r["mean_null_v"] < r["bar_null_v"]
                  and r["bar_shuffle"][0] <= r["shuffled_ratio"]
                  <= r["bar_shuffle"][1])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # (a) replicates claim (7a) exactly (lattice-independent).
        self.assertAlmostEqual(r["mean_null_v"],
                               self.by_id["(7)"]["mean_null_v"], places=12)

    def test_claim_14_tau_turn_cost_pass(self):
        r = self.by_id["(14)"]
        for (lat, tau), fit in sorted(r["fits"].items()):
            self.assertEqual(
                fit["verdict"],
                "PASS" if abs(fit["slope"] - fit["expected_slope"])
                <= fit["bar_slope_tol"] and fit["r2"] >= fit["bar_r2"]
                else "FAIL")
            self.assertAlmostEqual(fit["slope"], math.log(tau), delta=0.05)
        self.assertEqual(r["verdict"], "PASS")
        # Six fits: 2 lattices x 3 taus.
        self.assertEqual(len(r["fits"]), 6)

    def test_claim_15_tau_honeycomb_pass(self):
        r = self.by_id["(15)"]
        expect = (all(a == 3 for a in r["argmins"].values())
                  and all(r["bar_vmin_bands"][tau][0] <= r["v_mins"][tau]
                          <= r["bar_vmin_bands"][tau][1] for tau in (0.6, 0.8, 0.95))
                  and r["gap_06_08"] >= r["bar_gap1"]
                  and r["gap_08_095"] >= r["bar_gap2"]
                  and all(abs(v - 1.0) <= r["bar_return_tol"]
                          for v in r["returns"].values()))
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # Position stays put at dm = 3 while depth moves with tau.
        self.assertLess(r["v_mins"][0.95], r["v_mins"][0.8])
        self.assertLess(r["v_mins"][0.8], r["v_mins"][0.6])

    def test_claim_16_tau_square_pass(self):
        r = self.by_id["(16)"]
        expect = (all(a == 2 for a in r["argmins"].values())
                  and all(r["bar_vmin_bands"][tau][0] <= r["v_mins"][tau]
                          <= r["bar_vmin_bands"][tau][1] for tau in (0.6, 0.8, 0.95))
                  and r["gap_06_08"] >= r["bar_gap1"]
                  and r["gap_08_095"] >= r["bar_gap2"]
                  and all(abs(v - 1.0) <= r["bar_return_tol"]
                          for v in r["returns"].values()))
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # Position stays put at dm = 2 while depth moves with tau.
        self.assertLess(r["v_mins"][0.95], r["v_mins"][0.8])
        self.assertLess(r["v_mins"][0.8], r["v_mins"][0.6])

    def test_claim_17_tau_separation_pass(self):
        r = self.by_id["(17)"]
        expect = r["position_ok"] and r["depth_ok"]
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # It combines claims (15) and (16), not a new measurement.
        self.assertEqual(r["honeycomb_v_mins"],
                         self.by_id["(15)"]["v_mins"])
        self.assertEqual(r["square_v_mins"],
                         self.by_id["(16)"]["v_mins"])

    def test_claim_18_tau_decoherence_pass(self):
        r = self.by_id["(18)"]
        means = r["sweep"]["mean_v"]
        expect = (r["v_sigma_0.5"] <= r["bar_v05"]
                  and r["v_sigma_0.5"] <= r["v_sigma_0"] - r["bar_drop"]
                  and means[2] < r["v_sigma_0"]
                  and r["bar_plateau"][0] <= r["v_sigma_1.0"]
                  <= r["bar_plateau"][1])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["tau"], 0.95)
        # The plateau: V(1.0) is not below V(0.5) by much.
        self.assertLess(abs(r["v_sigma_1.0"] - r["v_sigma_0.5"]), 0.1)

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
        # Square headline sweeps repeat on the second seeds too.
        rsv = self.repeat["square_visibility"]
        rsd = self.repeat["square_decoherence"]
        self.assertEqual(rsv["verdict"], "PASS")
        self.assertEqual(rsd["verdict"], "PASS")
        frozen_v2 = self.by_id["(10)"]["v_dm2"]
        self.assertAlmostEqual(rsv["v_dm2"], frozen_v2, delta=0.05)
        frozen_sq_v05 = self.by_id["(12)"]["v_sigma_0.5"]
        self.assertAlmostEqual(rsd["v_sigma_0.5"], frozen_sq_v05, delta=0.05)
        # Tau headline sweeps repeat on the second seeds too.
        rth = self.repeat["tau_honeycomb_visibility"]
        rts = self.repeat["tau_square_visibility"]
        rtd = self.repeat["tau_decoherence"]
        self.assertEqual(rth["verdict"], "PASS")
        self.assertEqual(rts["verdict"], "PASS")
        self.assertEqual(rtd["verdict"], "PASS")
        # Position still stays put on the second seeds.
        self.assertEqual(rth["argmins"], {0.6: 3, 0.8: 3, 0.95: 3})
        self.assertEqual(rts["argmins"], {0.6: 2, 0.8: 2, 0.95: 2})
        # Mean and spread against the frozen-seed run (V_min per tau).
        for tau in (0.6, 0.8, 0.95):
            self.assertAlmostEqual(
                rth["v_mins"][tau], self.by_id["(15)"]["v_mins"][tau],
                delta=0.08)
            self.assertAlmostEqual(
                rts["v_mins"][tau], self.by_id["(16)"]["v_mins"][tau],
                delta=0.08)
        frozen_tau_v05 = self.by_id["(18)"]["v_sigma_0.5"]
        self.assertAlmostEqual(rtd["v_sigma_0.5"], frozen_tau_v05,
                               delta=0.05)

    def test_square_decoherence_sweep_baseline_is_point_estimate(self):
        # Sweep-wiring check: at sigma = 0 the square sweep must equal
        # the point estimate V = 0.7082 (straight + 1-turn pair).
        pair = lab._square_decoherence_pair()
        sweep = lab._decoherence_means([0.0], amplitudes=pair)
        from bee_superposition_microtubule import superposition as sp
        self.assertAlmostEqual(sweep["mean_v"][0],
                               sp.visibility(pair), places=12)
        self.assertAlmostEqual(sp.visibility(pair), 0.7082, places=4)

    def test_report_counts_passes(self):
        text = lab.report(self.results, repeat=self.repeat)
        n_pass = sum(1 for r in self.results if r["verdict"] == "PASS")
        self.assertIn(f"{n_pass}/18 claims pass", text)


if __name__ == "__main__":
    unittest.main()
