# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the 20-seed sigma-depth run (v0.1.6): the Jensen lift
in mean V_min, barred at last on 20 fresh frozen seeds 101-120,
the tighter spread-ratio bars, and the NEW exact-variance
3-sigma transmission bands of the 20-seed product mean. All bars
are the preregistered ones (PREREG.md v0.1.6 addendum). The sweep
runs on 8-step paths at w = 8, h = 0.5, so the sigma = 0.05 row
reproduces the v0.1.4 w = 8 row exactly on the same seed set."""
import cmath
import math
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import lab
from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, W, STEPS_SIGMA = 0.5, 8, 8
SIGMAS = (0.025, 0.05, 0.1, 0.2)
SEEDS20 = tuple(range(101, 121))
SEEDS20_REPEAT = tuple(range(121, 141))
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


class TestSigma20Analytic(unittest.TestCase):
    def test_seed_set_is_fresh_and_unseen(self):
        # The 20 frozen seeds (101-120) and the 20 repeat seeds
        # (121-140) are unseen by every prior run: the 100-seed
        # diagnostic saw 1-100, the frozen/second sets sit inside
        # 1-100, and the pilot is seed 99.
        self.assertEqual(lab.SEEDS20, SEEDS20)
        self.assertEqual(lab.SEEDS20_REPEAT, SEEDS20_REPEAT)
        self.assertEqual(len(set(SEEDS20)), 20)
        self.assertEqual(len(set(SEEDS20_REPEAT)), 20)
        self.assertFalse(set(SEEDS20) & set(SEEDS20_REPEAT))
        self.assertFalse(set(SEEDS20) & set(range(1, 101)))
        self.assertFalse(set(SEEDS20_REPEAT) & set(range(1, 101)))
        self.assertFalse(set(SEEDS20) & set(lab.FROZEN_SEEDS))
        self.assertFalse(set(SEEDS20) & set(lab.SECOND_SEEDS))

    def test_default_sigma_reproduces_w8_exactly_on_20_seeds(self):
        # The sigma machinery at sigma = 0.05 must reproduce the
        # v0.1.4 w = 8 numbers exactly on the SAME 20-seed set --
        # and the sigma = 0.05 row must equal the default-sigma row
        # exactly (the parameter defaults to DISORDER_SIGMA = 0.05).
        self.assertEqual(lab._visibility_curve(disorder_sigma=0.05,
                                               width=8, steps=STEPS_SIGMA,
                                               seeds=SEEDS20),
                         lab._visibility_curve(width=8, steps=STEPS_SIGMA,
                                               seeds=SEEDS20))
        self.assertEqual(lab._square_visibility_curve(
            disorder_sigma=0.05, width=8, steps=STEPS_SIGMA,
            seeds=SEEDS20),
            lab._square_visibility_curve(width=8, steps=STEPS_SIGMA,
                                         seeds=SEEDS20))
        r23 = lab.claim_w_honeycomb_visibility(seeds=SEEDS20)
        r32 = lab.claim_sigma20_honeycomb_visibility()
        self.assertAlmostEqual(r32["v_mins"][0.05], r23["v_mins"][8],
                               places=9)
        r24 = lab.claim_w_square_visibility(seeds=SEEDS20)
        r33 = lab.claim_sigma20_square_visibility()
        self.assertAlmostEqual(r33["v_mins"][0.05], r24["v_mins"][8],
                               places=9)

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


class TestSigma20LabClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r32 = lab.claim_sigma20_honeycomb_visibility()
        cls.r33 = lab.claim_sigma20_square_visibility()
        cls.r34 = lab.claim_sigma20_spread()
        cls.r35 = lab.claim_sigma20_transmission()
        cls.r36 = lab.claim_sigma20_separation()
        cls.repeat20 = lab.repeat_20seeds()

    def test_claim_32_honeycomb_lift(self):
        r = self.r32
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        for sigma in SIGMAS:
            lo, hi = r["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r["v_mins"][sigma], lo)
            self.assertLessEqual(r["v_mins"][sigma], hi)
            self.assertLessEqual(abs(r["returns"][sigma] - 1.0),
                                 r["bar_return_tol"])
        # The mean rise is BARRED now (not merely reported): it must
        # sit inside [0.00, 0.10], near the quadrature rise 0.0385.
        self.assertGreaterEqual(r["vmin_rise_020_0025"],
                                r["bar_rise"][0])
        self.assertLessEqual(r["vmin_rise_020_0025"],
                             r["bar_rise"][1])
        self.assertAlmostEqual(r["vmin_rise_020_0025"],
                               r["v_mins"][0.2] - r["v_mins"][0.025],
                               places=9)
        self.assertAlmostEqual(r["quad_rise"], 0.0385, places=4)

    def test_claim_33_square_lift(self):
        r = self.r33
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        for sigma in SIGMAS:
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
        self.assertAlmostEqual(r["quad_rise"], 0.0669, places=4)

    def test_claim_34_spread_holds_tighter_bars(self):
        r = self.r34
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
        # Each ratio inside its TIGHTER 20-seed bar, on both lattices.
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
        # The 20-seed bars are strictly tighter than the 5-seed bars.
        self.assertGreater(r["bar_ratio_020_005"][0], 1.8)
        self.assertLess(r["bar_ratio_020_005"][1], 5.0)
        self.assertGreater(r["bar_ratio_010_0025"][0], 2.2)
        self.assertLess(r["bar_ratio_010_0025"][1], 6.0)
        self.assertGreater(r["bar_ratio_020_0025"][0], 3.5)
        self.assertLess(r["bar_ratio_020_0025"][1], 10.0)

    def test_claim_35_transmission_centred_new_bands(self):
        r = self.r35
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
        # The claim (35) bands are NEW and differ from claim (30)'s
        # frozen bands: tighter at sigma = 0.2 (exact-variance
        # 3-sigma of the 20-seed mean, not the 5-seed normal
        # approximation). The v0.1.5 repeat FAIL is not papered over:
        # claim (30)'s band at sigma = 0.2 is still [0.24, 1.76].
        self.assertEqual(r["bar_ratio"][0.2], (0.59, 1.41))
        self.assertEqual(lab.BAR_SIGMA_T_RATIO[0.2], (0.24, 1.76))

    def test_claim_36_separation_combines_32_33_34_35(self):
        r = self.r36
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["position_ok"])
        self.assertTrue(r["rise_ok"])
        self.assertTrue(r["spread_ok"])
        self.assertTrue(r["transmission_ok"])
        self.assertEqual(r["combination_of"],
                         ["(32)", "(33)", "(34)", "(35)"])
        self.assertEqual(r["honeycomb_v_mins"], self.r32["v_mins"])
        self.assertEqual(r["square_v_mins"], self.r33["v_mins"])
        self.assertEqual(r["honeycomb_sds"], self.r34["honeycomb_sds"])
        self.assertEqual(r["square_sds"], self.r34["square_sds"])
        self.assertEqual(r["t_ratios"], self.r35["t_ratios"])

    def test_vmin_near_quadrature(self):
        # 20-seed means sit near the quadrature E[V] predictions
        # (within 0.10 -- the sigma = 0.2 mean carries the largest
        # estimator scatter, sd of the 20-seed mean 0.031 / 0.028).
        for sigma in SIGMAS:
            self.assertAlmostEqual(self.r32["v_mins"][sigma],
                                   QUAD_HC_EV[sigma], delta=0.10)
            self.assertAlmostEqual(self.r33["v_mins"][sigma],
                                   QUAD_SQ_EV[sigma], delta=0.10)

    def test_20seed_repeat(self):
        rep = self.repeat20
        self.assertEqual(rep["seeds"], list(SEEDS20_REPEAT))
        r32 = rep["sigma20_honeycomb_visibility"]
        r33 = rep["sigma20_square_visibility"]
        r34 = rep["sigma20_spread"]
        r35 = rep["sigma20_transmission"]
        # Position still stays put on the repeat seeds.
        self.assertEqual(r32["argmins"],
                         {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3})
        self.assertEqual(r33["argmins"],
                         {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2})
        # The repeat means stay inside the PREREGISTERED claim (32) /
        # (33) bands on a fresh seed set -- that is the repeat's
        # check, not a new tolerance.
        for sigma in SIGMAS:
            lo, hi = self.r32["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r32["v_mins"][sigma], lo)
            self.assertLessEqual(r32["v_mins"][sigma], hi)
            lo, hi = self.r33["bar_vmin_bands"][sigma]
            self.assertGreaterEqual(r33["v_mins"][sigma], lo)
            self.assertLessEqual(r33["v_mins"][sigma], hi)
        # The repeat rises stay inside the barred rise intervals.
        self.assertGreaterEqual(r32["vmin_rise_020_0025"],
                                self.r32["bar_rise"][0])
        self.assertLessEqual(r32["vmin_rise_020_0025"],
                             self.r32["bar_rise"][1])
        self.assertGreaterEqual(r33["vmin_rise_020_0025"],
                                self.r33["bar_rise"][0])
        self.assertLessEqual(r33["vmin_rise_020_0025"],
                             self.r33["bar_rise"][1])
        # The repeat spread ordering holds on both lattices.
        self.assertTrue(r34["ordering_ok"])
        # The repeat transmission ratios stay inside the claim (35)
        # bands on a fresh seed set.
        for sigma in SIGMAS:
            lo, hi = self.r35["bar_ratio"][sigma]
            self.assertGreaterEqual(r35["t_ratios"][sigma], lo)
            self.assertLessEqual(r35["t_ratios"][sigma], hi)
        # Verdicts follow from the numbers (PASS or honest FAIL).
        for r in (r32, r33, r34, r35):
            self.assertIn(r["verdict"], ("PASS", "FAIL"))


if __name__ == "__main__":
    unittest.main()
