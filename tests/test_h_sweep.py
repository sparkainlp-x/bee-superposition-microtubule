# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the h sweep (v0.1.3): barrier height as a parameter of
the per-link law, the analytic h-invariance of V_min on both
lattices, the (1 - h)^6 transmission scaling, the h-invariance of
the turn-cost slope, and the position/depth-vs-transmission
separation. All bars are the preregistered ones (PREREG.md)."""
import cmath
import math
import random
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import lab
from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, W, STEPS = 0.5, 6, 6
HEIGHTS = (0.0, 0.25, 0.5, 0.75)
# Analytic V_min values (no disorder), the same at every h (PREREG.md):
# honeycomb V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658 at dm = 3;
# square V_min = (1 - 0.8) / (1 + 0.8) = 0.1111 at dm = 2.
ANALYTIC_HC_VMIN = 0.1658
ANALYTIC_SQ_VMIN = 0.1111


def _hand_v(dm, phase_per_turn, h=0.5):
    """V of straight + dm-turn path, recomputed by hand from the
    inputs (no helper): a1 = 0.125 * (1 - h)^3, a2 = a1 * 0.8**(dm/2).
    The (1 - h)^3 factor is common to both amplitudes, so it cancels
    and the result is h-independent."""
    a1 = 0.125 * (1.0 - h) ** 3
    a2 = a1 * 0.8 ** (dm / 2.0)
    return abs(a1 + a2 * cmath.exp(1j * dm * phase_per_turn)) / (a1 + a2)


class TestHAnalytic(unittest.TestCase):
    def test_vmin_is_h_invariant_no_disorder(self):
        # No disorder (rng=None): V_min is exactly the analytic value
        # at every h, on both lattices -- the (1 - h)^w factor cancels.
        for h in HEIGHTS:
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS),
                                   hc.path_with_turns(STEPS, 3)], h, W)["visibility"]
            self.assertAlmostEqual(got_hc, ANALYTIC_HC_VMIN, places=4)
            self.assertAlmostEqual(got_hc, _hand_v(3, math.pi / 3, h),
                                   places=9)
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS),
                                   sq.path_with_turns(STEPS, 2)], h, W,
                                  lattice=sq)["visibility"]
            self.assertAlmostEqual(got_sq, ANALYTIC_SQ_VMIN, places=4)
            self.assertAlmostEqual(got_sq, _hand_v(2, math.pi / 2, h),
                                   places=9)

    def test_full_curve_is_h_invariant_no_disorder(self):
        # Every point of both analytic curves, at every h.
        hc_expected = [1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766]
        sq_expected = [1.0000, 0.7082, 0.1111, 0.7168, 1.0000]
        for h in HEIGHTS:
            for dm, expected in enumerate(hc_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 3, h),
                                       expected, places=4)
            for dm, expected in enumerate(sq_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 2, h),
                                       expected, places=4)

    def test_transmission_scales_with_one_minus_h(self):
        # Straight path, no disorder: T = (1 - h)^6 exactly.
        straight = hc.straight_path((1, 0), STEPS)
        for h in HEIGHTS:
            self.assertAlmostEqual(sp.transmission(straight, h, W),
                                   (1.0 - h) ** 6, places=12)
        # One-turn path: T = 0.8 * (1 - h)^6.
        one = hc.path_with_turns(STEPS, 1)
        for h in HEIGHTS:
            self.assertAlmostEqual(sp.transmission(one, h, W),
                                   0.8 * (1.0 - h) ** 6, places=12)

    def test_hand_row_prereg_honeycomb_h_0_25(self):
        # THE preregistered hand row: V of straight + 3-turn honeycomb
        # path at h = 0.25, no disorder: (1 - 0.8^1.5) / (1 + 0.8^1.5).
        expected = (1 - 0.8 ** 1.5) / (1 + 0.8 ** 1.5)
        self.assertAlmostEqual(expected, 0.1658, places=4)
        got = sp.superpose([hc.straight_path((1, 0), STEPS),
                            hc.path_with_turns(STEPS, 3)], 0.25, W)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_return_is_one_for_every_h(self):
        # Phases back in phase: V = 1 regardless of magnitudes or h.
        for h in HEIGHTS:
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS),
                                   sq.path_with_turns(STEPS, 4)], h, W,
                                  lattice=sq)["visibility"]
            self.assertAlmostEqual(got_sq, 1.0, places=12)
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS + 1),
                                   hc.path_with_turns(STEPS + 1, 6)], h, W)["visibility"]
            self.assertAlmostEqual(got_hc, 1.0, places=12)

    def test_height_rejects_out_of_range(self):
        p = hc.straight_path((1, 0), STEPS)
        for bad in (-0.1, 1.1):
            with self.assertRaises(ValueError):
                sp.transmission(p, bad, W)

    def test_default_height_reproduces_0_5_exactly(self):
        # The h machinery at h = 0.5 must reproduce the v0.1.0/v0.1.1/
        # v0.1.2 numbers exactly (claims 2, 3, 9, 10, 11, 15, 16).
        self.assertEqual(lab._visibility_curve(),
                         lab._visibility_curve(height=0.5))
        self.assertEqual(lab._square_visibility_curve(),
                         lab._square_visibility_curve(height=0.5))
        self.assertEqual(lab.claim_turn_cost()["slope"],
                         lab.claim_turn_cost(height=0.5)["slope"])
        self.assertEqual(lab.claim_square_turn_cost()["slope"],
                         lab.claim_square_turn_cost(height=0.5)["slope"])
        r15 = lab.claim_tau_honeycomb_visibility()
        r19 = lab.claim_h_honeycomb_visibility()
        self.assertAlmostEqual(r19["v_mins"][0.5], r15["v_mins"][0.8],
                               places=9)
        r16 = lab.claim_tau_square_visibility()
        r20 = lab.claim_h_square_visibility()
        self.assertAlmostEqual(r20["v_mins"][0.5], r16["v_mins"][0.8],
                               places=9)


class TestHLabClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = lab._h_curves()
        cls.r19 = lab.claim_h_honeycomb_visibility()
        cls.r20 = lab.claim_h_square_visibility()
        cls.r21 = lab.claim_h_transmission()
        cls.r22 = lab.claim_h_separation()

    def test_claim_19_honeycomb_position_and_depth_stay_put(self):
        r = self.r19
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.0: 3, 0.25: 3, 0.5: 3, 0.75: 3})
        for h in HEIGHTS:
            lo, hi = r["bar_vmin_band"]
            self.assertGreaterEqual(r["v_mins"][h], lo)
            self.assertLessEqual(r["v_mins"][h], hi)
            self.assertLessEqual(abs(r["returns"][h] - 1.0),
                                 r["bar_return_tol"])
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])

    def test_claim_20_square_position_and_depth_stay_put(self):
        r = self.r20
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.0: 2, 0.25: 2, 0.5: 2, 0.75: 2})
        for h in HEIGHTS:
            lo, hi = r["bar_vmin_band"]
            self.assertGreaterEqual(r["v_mins"][h], lo)
            self.assertLessEqual(r["v_mins"][h], hi)
            self.assertLessEqual(abs(r["returns"][h] - 1.0),
                                 r["bar_return_tol"])
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])

    def test_claim_21_transmission_falls_as_one_minus_h_to_the_sixth(self):
        r = self.r21
        self.assertEqual(r["verdict"], "PASS")
        for h in HEIGHTS[1:]:
            lo, hi = r["bar_ratio"]
            self.assertGreaterEqual(r["relative_ratios"][h], lo)
            self.assertLessEqual(r["relative_ratios"][h], hi)
            self.assertAlmostEqual(r["analytic_ratios"][h],
                                   (1.0 - h) ** 6, places=12)
        # Turn-cost slopes stay log(0.8) at every h, both lattices.
        for h in HEIGHTS:
            for fits in (r["honeycomb_fits"], r["square_fits"]):
                self.assertAlmostEqual(fits[h]["slope"], math.log(0.8),
                                       delta=0.05)
                self.assertGreaterEqual(fits[h]["r2"], 0.90)
        # The square fits replicate the honeycomb fits exactly
        # (same draws, same law) -- a replication, not independent.
        for h in HEIGHTS:
            self.assertEqual(r["square_fits"][h]["slope"],
                             r["honeycomb_fits"][h]["slope"])
            self.assertEqual(r["square_fits"][h]["r2"],
                             r["honeycomb_fits"][h]["r2"])

    def test_claim_22_separation_combines_19_20_21(self):
        r = self.r22
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["position_ok"])
        self.assertTrue(r["depth_ok"])
        self.assertTrue(r["transmission_ok"])
        self.assertEqual(r["combination_of"], ["(19)", "(20)", "(21)"])
        self.assertEqual(r["honeycomb_v_mins"], self.r19["v_mins"])
        self.assertEqual(r["square_v_mins"], self.r20["v_mins"])
        self.assertEqual(r["t_ratios"], self.r21["t_ratios"])

    def test_vmin_near_analytic(self):
        # Frozen-seed means sit near (slightly above, disorder lifts
        # a near-cancellation) the analytic no-disorder values.
        for h in HEIGHTS:
            self.assertAlmostEqual(self.r19["v_mins"][h],
                                   ANALYTIC_HC_VMIN, delta=0.08)
            self.assertAlmostEqual(self.r20["v_mins"][h],
                                   ANALYTIC_SQ_VMIN, delta=0.08)

    def test_h0_curve_near_other_h_curves(self):
        # The h = 0 clamp moves V_min only a little: the h = 0 curve
        # is within 0.02 of the h = 0.5 curve at every dm.
        for dm in range(6):
            self.assertLess(abs(self.curves[0.0]["honeycomb_curve"][dm]
                                - self.curves[0.5]["honeycomb_curve"][dm]),
                            0.02)
        for dm in range(5):
            self.assertLess(abs(self.curves[0.0]["square_curve"][dm]
                                - self.curves[0.5]["square_curve"][dm]),
                            0.02)


if __name__ == "__main__":
    unittest.main()
