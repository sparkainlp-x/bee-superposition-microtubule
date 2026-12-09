# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the w sweep (v0.1.4): barrier width as a parameter of
the per-link law, the analytic w-invariance of V_min on both
lattices in the no-disorder limit, the disorder growth with w (the
h sweep could not test it: its disorder count was fixed at 6), the
0.5^w transmission scaling, the w-invariance of the turn-cost
slope, and the position/depth-vs-transmission separation. All bars
are the preregistered ones (PREREG.md). The sweep runs on 8-step
paths so every w is a real block of w links."""
import cmath
import math
import random
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import lab
from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, STEPS_W = 0.5, 8
WIDTHS = (0, 2, 4, 6, 8)
# Analytic V_min values (no disorder), the same at every w (PREREG.md):
# honeycomb V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658 at dm = 3;
# square V_min = (1 - 0.8) / (1 + 0.8) = 0.1111 at dm = 2.
ANALYTIC_HC_VMIN = 0.1658
ANALYTIC_SQ_VMIN = 0.1111


def _hand_v(dm, phase_per_turn, w=6):
    """V of straight + dm-turn path, recomputed by hand from the
    inputs (no helper): a1 = 0.5^(w/2), a2 = a1 * 0.8**(dm/2).
    The 0.5^(w/2) factor is common to both amplitudes, so it
    cancels and the result is w-independent."""
    a1 = 0.5 ** (w / 2.0)
    a2 = a1 * 0.8 ** (dm / 2.0)
    return abs(a1 + a2 * cmath.exp(1j * dm * phase_per_turn)) / (a1 + a2)


class TestWAnalytic(unittest.TestCase):
    def test_vmin_is_w_invariant_no_disorder(self):
        # No disorder (rng=None): V_min is exactly the analytic value
        # at every w, on both lattices -- the (1 - h)^w factor cancels.
        for w in WIDTHS:
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS_W),
                                   hc.path_with_turns(STEPS_W, 3)], H, w)["visibility"]
            self.assertAlmostEqual(got_hc, ANALYTIC_HC_VMIN, places=4)
            self.assertAlmostEqual(got_hc, _hand_v(3, math.pi / 3, w),
                                   places=9)
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS_W),
                                   sq.path_with_turns(STEPS_W, 2)], H, w,
                                  lattice=sq)["visibility"]
            self.assertAlmostEqual(got_sq, ANALYTIC_SQ_VMIN, places=4)
            self.assertAlmostEqual(got_sq, _hand_v(2, math.pi / 2, w),
                                   places=9)

    def test_full_curve_is_w_invariant_no_disorder(self):
        # Every point of both analytic curves, at every w.
        hc_expected = [1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766]
        sq_expected = [1.0000, 0.7082, 0.1111, 0.7168, 1.0000]
        for w in WIDTHS:
            for dm, expected in enumerate(hc_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 3, w),
                                       expected, places=4)
            for dm, expected in enumerate(sq_expected):
                self.assertAlmostEqual(_hand_v(dm, math.pi / 2, w),
                                       expected, places=4)

    def test_transmission_scales_with_half_to_w(self):
        # Straight path, no disorder: T = 0.5^w exactly.
        straight = hc.straight_path((1, 0), STEPS_W)
        for w in WIDTHS:
            self.assertAlmostEqual(sp.transmission(straight, H, w),
                                   0.5 ** w, places=12)
        # One-turn path: T = 0.8 * 0.5^w.
        one = hc.path_with_turns(STEPS_W, 1)
        for w in WIDTHS:
            self.assertAlmostEqual(sp.transmission(one, H, w),
                                   0.8 * 0.5 ** w, places=12)
        # w = 0 is the informative edge: no barrier at all, T = 1.
        self.assertAlmostEqual(sp.transmission(straight, H, 0), 1.0,
                               places=12)

    def test_hand_row_prereg_honeycomb_w_4(self):
        # THE preregistered hand row: V of straight + 3-turn honeycomb
        # path at w = 4, no disorder: (1 - 0.8^1.5) / (1 + 0.8^1.5).
        expected = (1 - 0.8 ** 1.5) / (1 + 0.8 ** 1.5)
        self.assertAlmostEqual(expected, 0.1658, places=4)
        got = sp.superpose([hc.straight_path((1, 0), STEPS_W),
                            hc.path_with_turns(STEPS_W, 3)], H, 4)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_return_is_one_for_every_w(self):
        # Phases back in phase: V = 1 regardless of magnitudes or w.
        for w in WIDTHS:
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS_W),
                                   sq.path_with_turns(STEPS_W, 4)], H, w,
                                  lattice=sq)["visibility"]
            self.assertAlmostEqual(got_sq, 1.0, places=12)
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS_W),
                                   hc.path_with_turns(STEPS_W, 6)], H, w)["visibility"]
            self.assertAlmostEqual(got_hc, 1.0, places=12)

    def test_width_clamps_to_edge_count(self):
        # The design fact that forced 8-step paths: on a 6-step path
        # w = 8 is IDENTICAL to w = 6 (clamped to the edge count),
        # while on an 8-step path w = 8 is a real block of 8 links.
        straight6 = hc.straight_path((1, 0), 6)
        self.assertAlmostEqual(sp.transmission(straight6, H, 8),
                               sp.transmission(straight6, H, 6), places=12)
        straight8 = hc.straight_path((1, 0), STEPS_W)
        self.assertAlmostEqual(sp.transmission(straight8, H, 8), 0.5 ** 8,
                               places=12)
        self.assertNotAlmostEqual(sp.transmission(straight8, H, 8),
                                  sp.transmission(straight8, H, 6), places=9)

    def test_default_width_reproduces_6_exactly(self):
        # The w machinery at w = 6 must reproduce the
        # v0.1.0/v0.1.1/v0.1.2/v0.1.3 numbers exactly (claims 2, 3, 9,
        # 10, 11, 15, 16, 19, 20) -- and the w = 6 row on 8-step paths
        # must equal the 6-step w = 6 row exactly (path length is not
        # a parameter of the law).
        self.assertEqual(lab._visibility_curve(),
                         lab._visibility_curve(width=6))
        self.assertEqual(lab._square_visibility_curve(),
                         lab._square_visibility_curve(width=6))
        self.assertEqual(lab.claim_turn_cost()["slope"],
                         lab.claim_turn_cost(width=6)["slope"])
        self.assertEqual(lab.claim_square_turn_cost()["slope"],
                         lab.claim_square_turn_cost(width=6)["slope"])
        self.assertEqual(lab._visibility_curve(),
                         lab._visibility_curve(width=6, steps=STEPS_W))
        self.assertEqual(lab._square_visibility_curve(),
                         lab._square_visibility_curve(width=6, steps=STEPS_W))
        self.assertEqual(lab.claim_turn_cost()["slope"],
                         lab.claim_turn_cost(width=6,
                                             steps=STEPS_W)["slope"])
        self.assertEqual(lab.claim_square_turn_cost()["slope"],
                         lab.claim_square_turn_cost(width=6,
                                                    steps=STEPS_W)["slope"])
        self.assertEqual(lab._honeycomb_return_dm6(),
                         lab._honeycomb_return_dm6(width=6, steps=STEPS_W))
        r15 = lab.claim_tau_honeycomb_visibility()
        r19 = lab.claim_h_honeycomb_visibility()
        r23 = lab.claim_w_honeycomb_visibility()
        self.assertAlmostEqual(r23["v_mins"][6], r19["v_mins"][0.5],
                               places=9)
        self.assertAlmostEqual(r23["v_mins"][6], r15["v_mins"][0.8],
                               places=9)
        r16 = lab.claim_tau_square_visibility()
        r20 = lab.claim_h_square_visibility()
        r24 = lab.claim_w_square_visibility()
        self.assertAlmostEqual(r24["v_mins"][6], r20["v_mins"][0.5],
                               places=9)
        self.assertAlmostEqual(r24["v_mins"][6], r16["v_mins"][0.8],
                               places=9)


class TestWLabClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = lab._w_curves()
        cls.r23 = lab.claim_w_honeycomb_visibility()
        cls.r24 = lab.claim_w_square_visibility()
        cls.r25 = lab.claim_w_transmission()
        cls.r26 = lab.claim_w_separation()

    def test_claim_23_honeycomb_position_and_depth(self):
        r = self.r23
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0: 3, 2: 3, 4: 3, 6: 3, 8: 3})
        for w in WIDTHS:
            lo, hi = r["bar_vmin_band"]
            self.assertGreaterEqual(r["v_mins"][w], lo)
            self.assertLessEqual(r["v_mins"][w], hi)
            self.assertLessEqual(abs(r["returns"][w] - 1.0),
                                 r["bar_return_tol"])
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])

    def test_claim_24_square_position_and_depth(self):
        r = self.r24
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0: 2, 2: 2, 4: 2, 6: 2, 8: 2})
        for w in WIDTHS:
            lo, hi = r["bar_vmin_band"]
            self.assertGreaterEqual(r["v_mins"][w], lo)
            self.assertLessEqual(r["v_mins"][w], hi)
            self.assertLessEqual(abs(r["returns"][w] - 1.0),
                                 r["bar_return_tol"])
        self.assertLessEqual(r["vmin_spread"], r["bar_spread"])

    def test_claim_25_transmission_falls_as_half_to_w(self):
        r = self.r25
        self.assertEqual(r["verdict"], "PASS")
        # T(0) = 1 exactly: w = 0 draws nothing.
        self.assertAlmostEqual(r["t_straight_w0"], 1.0, places=12)
        for w in WIDTHS[1:]:
            lo, hi = r["bar_ratio"]
            self.assertGreaterEqual(r["relative_ratios"][w], lo)
            self.assertLessEqual(r["relative_ratios"][w], hi)
            self.assertAlmostEqual(r["analytic_ratios"][w],
                                   0.5 ** w, places=12)
        # Turn-cost slopes stay log(0.8) at every w, both lattices.
        for w in WIDTHS:
            for fits in (r["honeycomb_fits"], r["square_fits"]):
                self.assertAlmostEqual(fits[w]["slope"], math.log(0.8),
                                       delta=0.05)
                self.assertGreaterEqual(fits[w]["r2"], 0.90)
        # The square fits replicate the honeycomb fits exactly
        # (same draws, same law) -- a replication, not independent.
        for w in WIDTHS:
            self.assertEqual(r["square_fits"][w]["slope"],
                             r["honeycomb_fits"][w]["slope"])
            self.assertEqual(r["square_fits"][w]["r2"],
                             r["honeycomb_fits"][w]["r2"])

    def test_claim_26_separation_combines_23_24_25(self):
        r = self.r26
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["position_ok"])
        self.assertTrue(r["depth_ok"])
        self.assertTrue(r["transmission_ok"])
        self.assertEqual(r["combination_of"], ["(23)", "(24)", "(25)"])
        self.assertEqual(r["honeycomb_v_mins"], self.r23["v_mins"])
        self.assertEqual(r["square_v_mins"], self.r24["v_mins"])
        self.assertEqual(r["t_ratios"], self.r25["t_ratios"])

    def test_vmin_near_analytic(self):
        # Frozen-seed means sit near (slightly above, disorder lifts
        # a near-cancellation) the analytic no-disorder values.
        for w in WIDTHS:
            self.assertAlmostEqual(self.r23["v_mins"][w],
                                   ANALYTIC_HC_VMIN, delta=0.08)
            self.assertAlmostEqual(self.r24["v_mins"][w],
                                   ANALYTIC_SQ_VMIN, delta=0.08)

    def test_w0_curve_is_analytic_exactly(self):
        # At w = 0 there are no disorder draws at all, so the
        # frozen-seed mean curve IS the analytic curve exactly.
        hc_expected = [1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766]
        sq_expected = [1.0000, 0.7082, 0.1111, 0.7168, 1.0000]
        for dm, expected in enumerate(hc_expected):
            self.assertAlmostEqual(
                self.curves[0]["honeycomb_curve"][dm], expected, places=4)
        for dm, expected in enumerate(sq_expected):
            self.assertAlmostEqual(
                self.curves[0]["square_curve"][dm], expected, places=4)
        self.assertAlmostEqual(self.curves[0]["honeycomb_return"], 1.0,
                               places=12)


if __name__ == "__main__":
    unittest.main()
