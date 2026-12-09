# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the sigma sweep (v0.1.5): disorder strength as a
parameter of the per-link law, the analytic sigma-invariance of
V_min on both lattices in the no-disorder limit, the growth of
the per-seed sd of V_min with sigma following the quadrature
scaling (sd ~ sigma * sqrt(w)), the sigma-invariance in
expectation of absolute transmission, the sigma-invariance of
the turn-cost slope, and the position-vs-spread separation. All
bars are the preregistered ones (PREREG.md). The sweep runs on
8-step paths at w = 8, h = 0.5, so the sigma = 0.05 row
reproduces the v0.1.4 w = 8 row exactly."""
import cmath
import math
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import lab
from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, W, STEPS_SIGMA = 0.5, 8, 8
SIGMAS = (0.025, 0.05, 0.1, 0.2)
# Analytic V_min values (no disorder), the same at every sigma (PREREG.md):
# honeycomb V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658 at dm = 3;
# square V_min = (1 - 0.8) / (1 + 0.8) = 0.1111 at dm = 2.
ANALYTIC_HC_VMIN = 0.1658
ANALYTIC_SQ_VMIN = 0.1111
# Quadrature E[V] per sigma (PREREG.md): honeycomb 0.1657 / 0.1654 /
# 0.1681 / 0.2042; square 0.1110 / 0.1113 / 0.1233 / 0.1779.
QUAD_HC_EV = {0.025: 0.1657, 0.05: 0.1654, 0.1: 0.1681, 0.2: 0.2042}
QUAD_SQ_EV = {0.025: 0.1110, 0.05: 0.1113, 0.1: 0.1233, 0.2: 0.1779}


def _hand_v(dm, phase_per_turn, w=8):
    """V of straight + dm-turn path, recomputed by hand from the
    inputs (no helper): a1 = 0.5^(w/2), a2 = a1 * 0.8**(dm/2).
    The 0.5^(w/2) factor is common to both amplitudes, so it
    cancels and the result is sigma-independent."""
    a1 = 0.5 ** (w / 2.0)
    a2 = a1 * 0.8 ** (dm / 2.0)
    return abs(a1 + a2 * cmath.exp(1j * dm * phase_per_turn)) / (a1 + a2)


class TestSigmaAnalytic(unittest.TestCase):
    def test_vmin_is_sigma_invariant_no_disorder(self):
        # No disorder (rng=None): V_min is exactly the analytic value
        # at every sigma, on both lattices -- the disorder strength
        # cannot move a no-disorder curve.
        for sigma in SIGMAS:
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS_SIGMA),
                                   hc.path_with_turns(STEPS_SIGMA, 3)],
                                  H, W, disorder_sigma=sigma)["visibility"]
            self.assertAlmostEqual(got_hc, ANALYTIC_HC_VMIN, places=4)
            self.assertAlmostEqual(got_hc, _hand_v(3, math.pi / 3),
                                   places=9)
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS_SIGMA),
                                   sq.path_with_turns(STEPS_SIGMA, 2)],
                                  H, W, lattice=sq,
                                  disorder_sigma=sigma)["visibility"]
            self.assertAlmostEqual(got_sq, ANALYTIC_SQ_VMIN, places=4)
            self.assertAlmostEqual(got_sq, _hand_v(2, math.pi / 2),
                                   places=9)

    def test_full_curve_is_sigma_invariant_no_disorder(self):
        # Every point of both analytic curves, at every sigma.
        hc_expected = [1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766]
        sq_expected = [1.0000, 0.7082, 0.1111, 0.7168, 1.0000]
        for sigma in SIGMAS:
            for dm, expected in enumerate(hc_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 3),
                                       expected, places=4)
            for dm, expected in enumerate(sq_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 2),
                                       expected, places=4)

    def test_transmission_is_sigma_invariant_no_disorder(self):
        # Straight path, no disorder: T = 0.5^8 exactly, at every sigma.
        straight = hc.straight_path((1, 0), STEPS_SIGMA)
        for sigma in SIGMAS:
            self.assertAlmostEqual(sp.transmission(straight, H, W,
                                                  disorder_sigma=sigma),
                                   0.5 ** 8, places=12)
        # One-turn path: T = 0.8 * 0.5^8.
        one = hc.path_with_turns(STEPS_SIGMA, 1)
        for sigma in SIGMAS:
            self.assertAlmostEqual(sp.transmission(one, H, W,
                                                  disorder_sigma=sigma),
                                   0.8 * 0.5 ** 8, places=12)

    def test_hand_row_prereg_honeycomb_sigma_0p1(self):
        # THE preregistered hand row: V of straight + 3-turn honeycomb
        # path at sigma = 0.1, no disorder: (1 - 0.8^1.5) / (1 + 0.8^1.5).
        expected = (1 - 0.8 ** 1.5) / (1 + 0.8 ** 1.5)
        self.assertAlmostEqual(expected, 0.1658, places=4)
        got = sp.superpose([hc.straight_path((1, 0), STEPS_SIGMA),
                            hc.path_with_turns(STEPS_SIGMA, 3)], H, W,
                           disorder_sigma=0.1)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_return_is_one_for_every_sigma(self):
        # Phases back in phase: V = 1 regardless of magnitudes or sigma.
        for sigma in SIGMAS:
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS_SIGMA),
                                   sq.path_with_turns(STEPS_SIGMA, 4)],
                                  H, W, lattice=sq,
                                  disorder_sigma=sigma)["visibility"]
            self.assertAlmostEqual(got_sq, 1.0, places=12)
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS_SIGMA),
                                   hc.path_with_turns(STEPS_SIGMA, 6)],
                                  H, W,
                                  disorder_sigma=sigma)["visibility"]
            self.assertAlmostEqual(got_hc, 1.0, places=12)

    def test_negative_disorder_sigma_rejected(self):
        straight = hc.straight_path((1, 0), STEPS_SIGMA)
        with self.assertRaises(ValueError):
            sp.transmission(straight, H, W, disorder_sigma=-0.1)
        with self.assertRaises(ValueError):
            sp.superpose([straight, straight], H, W, disorder_sigma=-1.0)

    def test_default_sigma_reproduces_w8_exactly(self):
        # The sigma machinery at sigma = 0.05 must reproduce the
        # v0.1.4 w = 8 numbers exactly (claims 23, 24, 25) -- and the
        # sigma = 0.05 row must equal the default-sigma row exactly
        # (the new parameter defaults to DISORDER_SIGMA = 0.05).
        self.assertEqual(lab._visibility_curve(disorder_sigma=0.05,
                                               width=8, steps=STEPS_SIGMA),
                         lab._visibility_curve(width=8, steps=STEPS_SIGMA))
        self.assertEqual(lab._square_visibility_curve(disorder_sigma=0.05,
                                                      width=8,
                                                      steps=STEPS_SIGMA),
                         lab._square_visibility_curve(width=8,
                                                      steps=STEPS_SIGMA))
        self.assertEqual(lab.claim_turn_cost(disorder_sigma=0.05, width=8,
                                             steps=STEPS_SIGMA)["slope"],
                         lab.claim_turn_cost(width=8,
                                             steps=STEPS_SIGMA)["slope"])
        self.assertEqual(lab.claim_square_turn_cost(disorder_sigma=0.05,
                                                    width=8,
                                                    steps=STEPS_SIGMA)["slope"],
                         lab.claim_square_turn_cost(width=8,
                                                    steps=STEPS_SIGMA)["slope"])
        self.assertEqual(lab._honeycomb_return_dm6(disorder_sigma=0.05,
                                                   width=8,
                                                   steps=STEPS_SIGMA),
                         lab._honeycomb_return_dm6(width=8,
                                                   steps=STEPS_SIGMA))
        r23 = lab.claim_w_honeycomb_visibility()
        r27 = lab.claim_sigma_honeycomb_visibility()
        self.assertAlmostEqual(r27["v_mins"][0.05], r23["v_mins"][8],
                               places=9)
        r24 = lab.claim_w_square_visibility()
        r28 = lab.claim_sigma_square_visibility()
        self.assertAlmostEqual(r28["v_mins"][0.05], r24["v_mins"][8],
                               places=9)


class TestSigmaLabClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = lab._sigma_curves()
        cls.r27 = lab.claim_sigma_honeycomb_visibility()
        cls.r28 = lab.claim_sigma_square_visibility()
        cls.r29 = lab.claim_sigma_spread()
        cls.r30 = lab.claim_sigma_transmission()
        cls.r31 = lab.claim_sigma_separation()

    def test_claim_27_honeycomb_position_and_depth(self):
        r = self.r27
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        for sigma in SIGMAS:
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        # The mean rise is reported with its quadrature prediction,
        # not barred (PREREG.md): it must equal the difference of
        # the two V_min values, and sit near the quadrature rise.
        self.assertAlmostEqual(r["vmin_rise_020_0025"],
                               r["v_mins"][0.2] - r["v_mins"][0.025],
                               places=9)
        self.assertAlmostEqual(r["quad_rise"], 0.0385, places=4)

    def test_claim_28_square_position_and_depth(self):
        r = self.r28
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        for sigma in SIGMAS:
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        self.assertAlmostEqual(r["vmin_rise_020_0025"],
                               r["v_mins"][0.2] - r["v_mins"][0.025],
                               places=9)
        self.assertAlmostEqual(r["quad_rise"], 0.0669, places=4)

    def test_claim_29_spread_grows_with_sigma(self):
        r = self.r29
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["ordering_ok"])
        self.assertTrue(r["ratios_ok"])
        # The ordering holds on both lattices.
        hc = r["honeycomb_sds"]
        sq = r["square_sds"]
        self.assertLess(hc[0.025], hc[0.05])
        self.assertLess(hc[0.05], hc[0.1])
        self.assertLess(hc[0.1], hc[0.2])
        self.assertLess(sq[0.025], sq[0.05])
        self.assertLess(sq[0.05], sq[0.1])
        self.assertLess(sq[0.1], sq[0.2])
        # Each ratio inside its bar, on both lattices.
        for ratios in (r["honeycomb_ratios"], r["square_ratios"]):
            self.assertGreaterEqual(ratios["r020_005"],
                                    r["bar_ratio_020_005"][0])
            self.assertLessEqual(ratios["r020_005"],
                                 r["bar_ratio_020_005"][1])
            self.assertGreaterEqual(ratios["r010_0025"],
                                    r["bar_ratio_010_0025"][0])
            self.assertLessEqual(ratios["r010_0025"],
                                 r["bar_ratio_010_0025"][1])
            self.assertGreaterEqual(ratios["r020_0025"],
                                    r["bar_ratio_020_0025"][0])
            self.assertLessEqual(ratios["r020_0025"],
                                 r["bar_ratio_020_0025"][1])

    def test_claim_30_transmission_centred_on_analytic(self):
        r = self.r30
        self.assertEqual(r["verdict"], "PASS")
        for sigma in SIGMAS:
            lo, hi = r["bar_ratio"][sigma]
            self.assertGreaterEqual(r["t_ratios"][sigma], lo)
            self.assertLessEqual(r["t_ratios"][sigma], hi)
        self.assertAlmostEqual(r["analytic_ratio"], 0.5 ** 8, places=12)
        # Turn-cost slopes stay log(0.8) at every sigma, both lattices.
        for sigma in SIGMAS:
            for fits in (r["honeycomb_fits"], r["square_fits"]):
                self.assertAlmostEqual(fits[sigma]["slope"], math.log(0.8),
                                       delta=0.05)
                self.assertGreaterEqual(fits[sigma]["r2"], 0.90)
        # The square fits replicate the honeycomb fits exactly
        # (same draws, same law) -- a replication, not independent.
        for sigma in SIGMAS:
            self.assertEqual(r["square_fits"][sigma]["slope"],
                             r["honeycomb_fits"][sigma]["slope"])
            self.assertEqual(r["square_fits"][sigma]["r2"],
                             r["honeycomb_fits"][sigma]["r2"])

    def test_claim_31_separation_combines_27_28_29_30(self):
        r = self.r31
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["position_ok"])
        self.assertTrue(r["spread_ok"])
        self.assertTrue(r["transmission_ok"])
        self.assertEqual(r["combination_of"],
                         ["(27)", "(28)", "(29)", "(30)"])
        self.assertEqual(r["honeycomb_v_mins"], self.r27["v_mins"])
        self.assertEqual(r["square_v_mins"], self.r28["v_mins"])
        self.assertEqual(r["honeycomb_sds"], self.r29["honeycomb_sds"])
        self.assertEqual(r["square_sds"], self.r29["square_sds"])
        self.assertEqual(r["t_ratios"], self.r30["t_ratios"])

    def test_vmin_near_quadrature(self):
        # Frozen-seed means sit near the quadrature E[V] predictions
        # (within 0.10 -- the sigma = 0.2 mean carries the largest
        # estimator scatter, sd of the 5-seed mean 0.062 / 0.057).
        for sigma in SIGMAS:
            self.assertAlmostEqual(self.r27["v_mins"][sigma],
                                   QUAD_HC_EV[sigma], delta=0.10)
            self.assertAlmostEqual(self.r28["v_mins"][sigma],
                                   QUAD_SQ_EV[sigma], delta=0.10)


if __name__ == "__main__":
    unittest.main()
