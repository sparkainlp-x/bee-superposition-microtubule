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
        cls.repeat20 = lab.repeat_20seeds()

    def test_all_thirty_six_claims_present(self):
        self.assertEqual(len(self.results), 36)
        self.assertEqual([r["id"] for r in self.results],
                         ["(1)", "(2)", "(3)", "(4)", "(5)", "(6)", "(7)",
                          "(8)", "(9)", "(10)", "(11)", "(12)", "(13)",
                          "(14)", "(15)", "(16)", "(17)", "(18)",
                          "(19)", "(20)", "(21)", "(22)",
                          "(23)", "(24)", "(25)", "(26)",
                          "(27)", "(28)", "(29)", "(30)", "(31)",
                          "(32)", "(33)", "(34)", "(35)", "(36)"])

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

    def test_claim_19_h_honeycomb_visibility_pass(self):
        r = self.by_id["(19)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.0: 3, 0.25: 3, 0.5: 3, 0.75: 3})
        # V_min is h-invariant: the spread across h is small, and the
        # h = 0.5 row reproduces the v0.1.2 tau = 0.8 value exactly.
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])
        self.assertAlmostEqual(r["v_mins"][0.5],
                               self.by_id["(15)"]["v_mins"][0.8], places=9)

    def test_claim_20_h_square_visibility_pass(self):
        r = self.by_id["(20)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.0: 2, 0.25: 2, 0.5: 2, 0.75: 2})
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])
        self.assertAlmostEqual(r["v_mins"][0.5],
                               self.by_id["(16)"]["v_mins"][0.8], places=9)

    def test_claim_21_h_transmission_scaling_pass(self):
        r = self.by_id["(21)"]
        self.assertEqual(r["verdict"], "PASS")
        for h in (0.25, 0.5, 0.75):
            self.assertGreaterEqual(r["relative_ratios"][h],
                                    r["bar_ratio"][0])
            self.assertLessEqual(r["relative_ratios"][h],
                                 r["bar_ratio"][1])
        for h in (0.0, 0.25, 0.5, 0.75):
            self.assertAlmostEqual(r["honeycomb_fits"][h]["slope"],
                                   math.log(0.8), delta=0.05)
            self.assertGreaterEqual(r["honeycomb_fits"][h]["r2"], 0.90)

    def test_claim_22_h_separation_pass(self):
        r = self.by_id["(22)"]
        self.assertEqual(r["verdict"], "PASS")
        # It combines claims (19), (20) and (21), not a new measurement.
        self.assertEqual(r["honeycomb_v_mins"],
                         self.by_id["(19)"]["v_mins"])
        self.assertEqual(r["square_v_mins"],
                         self.by_id["(20)"]["v_mins"])
        self.assertEqual(r["t_ratios"],
                         self.by_id["(21)"]["t_ratios"])

    def test_claim_27_sigma_honeycomb_pass(self):
        r = self.by_id["(27)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        # The sigma = 0.05 row reproduces the v0.1.4 w = 8 row exactly.
        self.assertAlmostEqual(r["v_mins"][0.05],
                               self.by_id["(23)"]["v_mins"][8], places=9)

    def test_claim_28_sigma_square_pass(self):
        r = self.by_id["(28)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        self.assertAlmostEqual(r["v_mins"][0.05],
                               self.by_id["(24)"]["v_mins"][8], places=9)

    def test_claim_29_sigma_spread_pass(self):
        r = self.by_id["(29)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["ordering_ok"])
        self.assertTrue(r["ratios_ok"])
        # The spread grows with sigma on both lattices.
        for sds in (r["honeycomb_sds"], r["square_sds"]):
            self.assertLess(sds[0.025], sds[0.05])
            self.assertLess(sds[0.05], sds[0.1])
            self.assertLess(sds[0.1], sds[0.2])

    def test_claim_30_sigma_transmission_pass(self):
        r = self.by_id["(30)"]
        self.assertEqual(r["verdict"], "PASS")
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_ratio"][sigma]
            self.assertGreaterEqual(r["t_ratios"][sigma], lo)
            self.assertLessEqual(r["t_ratios"][sigma], hi)
            self.assertAlmostEqual(r["honeycomb_fits"][sigma]["slope"],
                                   math.log(0.8), delta=0.05)
            self.assertGreaterEqual(r["honeycomb_fits"][sigma]["r2"], 0.90)

    def test_claim_31_sigma_separation_pass(self):
        r = self.by_id["(31)"]
        self.assertEqual(r["verdict"], "PASS")
        # It combines claims (27), (28), (29) and (30), not a new
        # measurement.
        self.assertEqual(r["honeycomb_v_mins"],
                         self.by_id["(27)"]["v_mins"])
        self.assertEqual(r["square_v_mins"],
                         self.by_id["(28)"]["v_mins"])
        self.assertEqual(r["honeycomb_sds"],
                         self.by_id["(29)"]["honeycomb_sds"])
        self.assertEqual(r["square_sds"],
                         self.by_id["(29)"]["square_sds"])
        self.assertEqual(r["t_ratios"],
                         self.by_id["(30)"]["t_ratios"])

    def test_claim_32_sigma20_honeycomb_lift_pass(self):
        r = self.by_id["(32)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        # The mean rise is BARRED now: inside [0.00, 0.10], near the
        # quadrature rise 0.0385 -- the lift the 5-seed frozen mean
        # could not show (-0.0024) is positive on 20 fresh seeds.
        self.assertGreaterEqual(r["vmin_rise_020_0025"],
                                r["bar_rise"][0])
        self.assertLessEqual(r["vmin_rise_020_0025"],
                             r["bar_rise"][1])
        self.assertAlmostEqual(r["vmin_rise_020_0025"],
                               r["v_mins"][0.2] - r["v_mins"][0.025],
                               places=9)
        # The sigma = 0.05 row reproduces the v0.1.4 w = 8 row exactly
        # on the same 20-seed set.
        self.assertAlmostEqual(r["v_mins"][0.05],
                               lab.claim_w_honeycomb_visibility(
                                   seeds=lab.SEEDS20)["v_mins"][8],
                               places=9)

    def test_claim_33_sigma20_square_lift_pass(self):
        r = self.by_id["(33)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        self.assertGreaterEqual(r["vmin_rise_020_0025"],
                                r["bar_rise"][0])
        self.assertLessEqual(r["vmin_rise_020_0025"],
                             r["bar_rise"][1])
        self.assertAlmostEqual(r["vmin_rise_020_0025"],
                               r["v_mins"][0.2] - r["v_mins"][0.025],
                               places=9)
        self.assertAlmostEqual(r["v_mins"][0.05],
                               lab.claim_w_square_visibility(
                                   seeds=lab.SEEDS20)["v_mins"][8],
                               places=9)

    def test_claim_34_sigma20_spread_pass(self):
        r = self.by_id["(34)"]
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["ordering_ok"])
        self.assertTrue(r["ratios_ok"])
        for sds in (r["honeycomb_sds"], r["square_sds"]):
            self.assertLess(sds[0.025], sds[0.05])
            self.assertLess(sds[0.05], sds[0.1])
            self.assertLess(sds[0.1], sds[0.2])

    def test_claim_35_sigma20_transmission_pass(self):
        r = self.by_id["(35)"]
        self.assertEqual(r["verdict"], "PASS")
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = r["bar_ratio"][sigma]
            self.assertGreaterEqual(r["t_ratios"][sigma], lo)
            self.assertLessEqual(r["t_ratios"][sigma], hi)
            self.assertAlmostEqual(r["honeycomb_fits"][sigma]["slope"],
                                   math.log(0.8), delta=0.05)
            self.assertGreaterEqual(r["honeycomb_fits"][sigma]["r2"], 0.90)

    def test_claim_36_sigma20_separation_pass(self):
        r = self.by_id["(36)"]
        self.assertEqual(r["verdict"], "PASS")
        # It combines claims (32), (33), (34) and (35), not a new
        # measurement.
        self.assertEqual(r["honeycomb_v_mins"],
                         self.by_id["(32)"]["v_mins"])
        self.assertEqual(r["square_v_mins"],
                         self.by_id["(33)"]["v_mins"])
        self.assertEqual(r["honeycomb_sds"],
                         self.by_id["(34)"]["honeycomb_sds"])
        self.assertEqual(r["square_sds"],
                         self.by_id["(34)"]["square_sds"])
        self.assertEqual(r["t_ratios"],
                         self.by_id["(35)"]["t_ratios"])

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
        # Sigma headline sweeps repeat on the second seeds too.
        rsh = self.repeat["sigma_honeycomb_visibility"]
        rss = self.repeat["sigma_square_visibility"]
        rsp = self.repeat["sigma_spread"]
        rst = self.repeat["sigma_transmission"]
        self.assertEqual(rsh["verdict"], "PASS")
        self.assertEqual(rss["verdict"], "PASS")
        self.assertEqual(rsp["verdict"], "PASS")
        # The sigma transmission repeat FAILS, honestly and by a
        # small margin: at sigma = 0.2 the second-seed mean ratio is
        # 1.8080 against the frozen upper edge 1.76 (seed 8's product
        # alone is 3.3364). The frozen claim (30) still PASSES; the
        # repeat exposes that the 3-sigma normal-approximation band
        # does not cover the skewed upper tail of the 5-seed product
        # mean at sigma = 0.2. The bar is frozen and stays put.
        self.assertEqual(rst["verdict"], "FAIL")
        self.assertAlmostEqual(rst["t_ratios"][0.2], 1.8080, places=4)
        self.assertGreater(rst["t_ratios"][0.2],
                           rst["bar_ratio"][0.2][1])
        for sigma in (0.025, 0.05, 0.1):
            lo, hi = rst["bar_ratio"][sigma]
            self.assertGreaterEqual(rst["t_ratios"][sigma], lo)
            self.assertLessEqual(rst["t_ratios"][sigma], hi)
        # Position still stays put on the second seeds.
        self.assertEqual(rsh["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        self.assertEqual(rss["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        # Mean and spread against the frozen-seed run (V_min per sigma).
        # The repeat means stay inside the PREREGISTERED claim (27) /
        # (28) bands on a fresh seed set -- that is the repeat's check,
        # not a new tolerance: the second-seed means run 0.03-0.21
        # above the frozen means (honeycomb 0.1947/0.2228/0.2770/
        # 0.3767 vs frozen 0.1652/0.1647/0.1638/0.1628; square
        # 0.1405/0.1693/0.2249/0.3285 vs frozen 0.1105/0.1100/
        # 0.1091/0.1084), i.e. the frozen set is a low draw and the
        # second set a high one; the 100-seed check (README) pins the
        # true mean between them, at the quadrature value. A fixed
        # 0.10 delta would fail here on the sigma = 0.1 and 0.2 rows
        # and is the wrong comparison for a sweep whose per-seed sd
        # reaches 0.09-0.14.
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = self.by_id["(27)"]["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(rsh["v_mins"][sigma], lo)
            self.assertLessEqual(rsh["v_mins"][sigma], hi)
            lo, hi = self.by_id["(28)"]["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(rss["v_mins"][sigma], lo)
            self.assertLessEqual(rss["v_mins"][sigma], hi)

    def test_20seed_repeat_passes(self):
        # The 20-seed repeat on seeds 121-140, checked against the
        # PREREGISTERED claim (32)-(35) bars on a fresh seed set --
        # that is the repeat's check, not a new tolerance.
        r32 = self.repeat20["sigma20_honeycomb_visibility"]
        r33 = self.repeat20["sigma20_square_visibility"]
        r34 = self.repeat20["sigma20_spread"]
        r35 = self.repeat20["sigma20_transmission"]
        self.assertEqual(r32["verdict"], "PASS")
        self.assertEqual(r33["verdict"], "PASS")
        self.assertEqual(r34["verdict"], "PASS")
        self.assertEqual(r35["verdict"], "PASS")
        # Position still stays put on the repeat seeds.
        self.assertEqual(r32["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        self.assertEqual(r33["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        # The repeat means stay inside the claim (32)/(33) bands.
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = self.by_id["(32)"]["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r32["v_mins"][sigma], lo)
            self.assertLessEqual(r32["v_mins"][sigma], hi)
            lo, hi = self.by_id["(33)"]["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r33["v_mins"][sigma], lo)
            self.assertLessEqual(r33["v_mins"][sigma], hi)
        # The repeat rises stay inside the barred rise intervals --
        # and land closer to the quadrature predictions than the
        # frozen set did (honeycomb rise 0.0422 vs quadrature
        # 0.0385, frozen 0.0078; square rise 0.0787 vs quadrature
        # 0.0669, frozen 0.0481). The frozen and repeat sets bracket
        # the quadrature value on both lattices.
        self.assertGreaterEqual(r32["vmin_rise_020_0025"],
                                self.by_id["(32)"]["bar_rise"][0])
        self.assertLessEqual(r32["vmin_rise_020_0025"],
                             self.by_id["(32)"]["bar_rise"][1])
        self.assertGreaterEqual(r33["vmin_rise_020_0025"],
                                self.by_id["(33)"]["bar_rise"][0])
        self.assertLessEqual(r33["vmin_rise_020_0025"],
                             self.by_id["(33)"]["bar_rise"][1])
        # The repeat spread ordering holds on both lattices.
        self.assertTrue(r34["ordering_ok"])
        # The repeat transmission ratios stay inside the claim (35)
        # bands -- including sigma = 0.2, where the 5-seed repeat
        # FAILED at 1.8080 against the frozen edge 1.76.
        for sigma in (0.025, 0.05, 0.1, 0.2):
            lo, hi = self.by_id["(35)"]["bar_ratio"][sigma]
            self.assertGreaterEqual(r35["t_ratios"][sigma], lo)
            self.assertLessEqual(r35["t_ratios"][sigma], hi)
        # Sweep-wiring check: at sigma = 0 the square sweep must equal
        # the point estimate V = 0.7082 (straight + 1-turn pair).
        pair = lab._square_decoherence_pair()
        sweep = lab._decoherence_means([0.0], amplitudes=pair)
        from bee_superposition_microtubule import superposition as sp
        self.assertAlmostEqual(sweep["mean_v"][0],
                               sp.visibility(pair), places=12)
        self.assertAlmostEqual(sp.visibility(pair), 0.7082, places=4)

    def test_report_counts_passes(self):
        text = lab.report(self.results, repeat=self.repeat,
                          repeat20=self.repeat20)
        n_pass = sum(1 for r in self.results if r["verdict"] == "PASS")
        self.assertIn(f"{n_pass}/36 claims pass", text)


if __name__ == "__main__":
    unittest.main()
