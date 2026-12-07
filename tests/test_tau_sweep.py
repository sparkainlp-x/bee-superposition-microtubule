# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the tau sweep (v0.1.2): tau as a parameter of the
per-link law, the analytic V_min values per tau on both lattices,
the position-vs-depth separation, and the decoherence spot-check
at tau = 0.95. All bars are the preregistered ones (PREREG.md)."""
import cmath
import math
import random
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import lab
from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, W, STEPS = 0.5, 6, 6
TAUS = (0.6, 0.8, 0.95)
# Analytic V_min values (no disorder), re-derived in PREREG.md:
# honeycomb V_min = (1 - tau^1.5) / (1 + tau^1.5);
# square V_min = (1 - tau) / (1 + tau).
ANALYTIC_HC_VMIN = {0.6: 0.3654, 0.8: 0.1658, 0.95: 0.0385}
ANALYTIC_SQ_VMIN = {0.6: 0.2500, 0.8: 0.1111, 0.95: 0.0256}


def _hand_v(dm, tau, phase_per_turn):
    """V of straight + dm-turn path, recomputed by hand from the
    inputs (no helper): a1 = 0.125, a2 = 0.125 * tau**(dm/2)."""
    a1 = 0.125
    a2 = 0.125 * tau ** (dm / 2.0)
    return abs(a1 + a2 * cmath.exp(1j * dm * phase_per_turn)) / (a1 + a2)


class TestTauParameter(unittest.TestCase):
    def test_default_tau_is_0_8(self):
        self.assertEqual(sp.TAU_TURN, 0.8)

    def test_tau_rejects_out_of_range(self):
        p = hc.straight_path((1, 0), STEPS)
        for bad in (0.0, -0.5, 1.5):
            with self.assertRaises(ValueError):
                sp.transmission(p, H, W, tau=bad)

    def test_transmission_scales_with_tau(self):
        # One-turn path: T = tau * 0.5**6 (no disorder).
        one = hc.path_with_turns(STEPS, 1)
        for tau in TAUS:
            self.assertAlmostEqual(
                sp.transmission(one, H, W, tau=tau), tau * 0.5 ** 6,
                places=12)
        # Straight path: tau does not enter (m = 0).
        straight = hc.straight_path((1, 0), STEPS)
        for tau in TAUS:
            self.assertAlmostEqual(
                sp.transmission(straight, H, W, tau=tau), 0.5 ** 6,
                places=12)

    def test_default_reproduces_tau_0_8_exactly(self):
        # Every earlier call (tau omitted) must equal tau = 0.8,
        # including with a seeded rng (same draws).
        for lattice, path_fn in ((None, hc.path_with_turns),
                                 (sq, sq.path_with_turns)):
            for m in range(6):
                p = path_fn(STEPS, m)
                a = sp.amplitude(p, H, W, rng=random.Random(42),
                                 lattice=lattice)
                b = sp.amplitude(p, H, W, rng=random.Random(42),
                                 lattice=lattice, tau=0.8)
                self.assertEqual(a, b)
                v_default = sp.superpose(
                    [hc.straight_path((1, 0), STEPS)
                     if lattice is None else sq.straight_path((1, 0), STEPS),
                     p], H, W, rng=random.Random(7),
                    lattice=lattice)["visibility"]
                v_tau = sp.superpose(
                    [hc.straight_path((1, 0), STEPS)
                     if lattice is None else sq.straight_path((1, 0), STEPS),
                     p], H, W, rng=random.Random(7),
                    lattice=lattice, tau=0.8)["visibility"]
                self.assertEqual(v_default, v_tau)

    def test_geometric_phase_does_not_depend_on_tau(self):
        # tau moves magnitudes only; the phase is the turn angle.
        for tau in TAUS:
            p = hc.path_with_turns(STEPS, 3)
            self.assertAlmostEqual(sp.geometric_phase(p), 3 * math.pi / 3,
                                   places=12)
            a = sp.amplitude(p, H, W, tau=tau)
            self.assertAlmostEqual(cmath.phase(a), math.pi, places=12)


class TestTauHandRows(unittest.TestCase):
    def test_hand_vmin_honeycomb_all_taus(self):
        for tau, expected in ANALYTIC_HC_VMIN.items():
            hand = _hand_v(3, tau, math.pi / 3)
            self.assertAlmostEqual(hand, expected, places=4)
            got = sp.superpose([hc.straight_path((1, 0), STEPS),
                                hc.path_with_turns(STEPS, 3)], H, W,
                               tau=tau)["visibility"]
            self.assertAlmostEqual(got, hand, places=9)

    def test_hand_vmin_square_all_taus(self):
        for tau, expected in ANALYTIC_SQ_VMIN.items():
            hand = _hand_v(2, tau, math.pi / 2)
            self.assertAlmostEqual(hand, expected, places=4)
            got = sp.superpose([sq.straight_path((1, 0), STEPS),
                                sq.path_with_turns(STEPS, 2)], H, W,
                               lattice=sq, tau=tau)["visibility"]
            self.assertAlmostEqual(got, hand, places=9)

    def test_hand_row_prereg_square_tau_0_95(self):
        # THE preregistered hand row: V of straight + 2-turn square
        # path at tau = 0.95, no disorder: (1 - 0.95) / (1 + 0.95).
        expected = (1 - 0.95) / (1 + 0.95)
        self.assertAlmostEqual(expected, 0.0256, places=4)
        got = sp.superpose([sq.straight_path((1, 0), STEPS),
                            sq.path_with_turns(STEPS, 2)], H, W,
                           lattice=sq, tau=0.95)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_return_is_one_for_every_tau(self):
        # Phases back in phase: V = 1 regardless of magnitudes.
        for tau in TAUS:
            got_sq = sp.superpose([sq.straight_path((1, 0), STEPS),
                                   sq.path_with_turns(STEPS, 4)], H, W,
                                  lattice=sq, tau=tau)["visibility"]
            self.assertAlmostEqual(got_sq, 1.0, places=12)
            got_hc = sp.superpose([hc.straight_path((1, 0), STEPS + 1),
                                   hc.path_with_turns(STEPS + 1, 6)], H, W,
                                  tau=tau)["visibility"]
            self.assertAlmostEqual(got_hc, 1.0, places=12)

    def test_full_analytic_curves(self):
        # Every point of both analytic curves, recomputed by hand.
        hc_expected = {
            0.6: [1.0000, 0.8684, 0.5449, 0.3654, 0.6451, 0.9108],
            0.8: [1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766],
            0.95: [1.0000, 0.8660, 0.5005, 0.0385, 0.5020, 0.8666],
        }
        sq_expected = {
            0.6: [1.0000, 0.7128, 0.2500, 0.7528, 1.0000],
            0.8: [1.0000, 0.7082, 0.1111, 0.7168, 1.0000],
            0.95: [1.0000, 0.7072, 0.0256, 0.7076, 1.0000],
        }
        for tau, curve in hc_expected.items():
            for dm, expected in enumerate(curve):
                self.assertAlmostEqual(_hand_v(dm, tau, math.pi / 3),
                                       expected, places=4)
        for tau, curve in sq_expected.items():
            for dm, expected in enumerate(curve):
                self.assertAlmostEqual(_hand_v(dm, tau, math.pi / 2),
                                       expected, places=4)


class TestTauLabClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = lab._tau_curves()
        cls.r14 = lab.claim_tau_turn_cost()
        cls.r15 = lab.claim_tau_honeycomb_visibility()
        cls.r16 = lab.claim_tau_square_visibility()
        cls.r17 = lab.claim_tau_separation()
        cls.r18 = lab.claim_tau_decoherence()

    def test_claim_14_turn_cost_all_taus_both_lattices(self):
        r = self.r14
        for (lat, tau), fit in sorted(r["fits"].items()):
            self.assertAlmostEqual(fit["slope"], math.log(tau), delta=0.05)
            self.assertGreaterEqual(fit["r2"], 0.90)
        self.assertEqual(r["verdict"], "PASS")

    def test_claim_15_honeycomb_position_stays_depth_moves(self):
        r = self.r15
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.6: 3, 0.8: 3, 0.95: 3})
        # Depth: V_min falls as tau rises.
        self.assertLess(r["v_mins"][0.95], r["v_mins"][0.8])
        self.assertLess(r["v_mins"][0.8], r["v_mins"][0.6])
        self.assertGreaterEqual(r["gap_06_08"], r["bar_gap1"])
        self.assertGreaterEqual(r["gap_08_095"], r["bar_gap2"])
        for tau in TAUS:
            lo, hi = r["bar_vmin_bands"][tau]
            self.assertGreaterEqual(r["v_mins"][tau], lo)
            self.assertLessEqual(r["v_mins"][tau], hi)
            self.assertLessEqual(abs(r["returns"][tau] - 1.0),
                                 r["bar_return_tol"])

    def test_claim_16_square_position_stays_depth_moves(self):
        r = self.r16
        self.assertEqual(r["verdict"], "PASS")
        self.assertEqual(r["argmins"], {0.6: 2, 0.8: 2, 0.95: 2})
        self.assertLess(r["v_mins"][0.95], r["v_mins"][0.8])
        self.assertLess(r["v_mins"][0.8], r["v_mins"][0.6])
        self.assertGreaterEqual(r["gap_06_08"], r["bar_gap1"])
        self.assertGreaterEqual(r["gap_08_095"], r["bar_gap2"])
        for tau in TAUS:
            lo, hi = r["bar_vmin_bands"][tau]
            self.assertGreaterEqual(r["v_mins"][tau], lo)
            self.assertLessEqual(r["v_mins"][tau], hi)
            self.assertLessEqual(abs(r["returns"][tau] - 1.0),
                                 r["bar_return_tol"])

    def test_claim_17_separation_combines_15_and_16(self):
        r = self.r17
        self.assertEqual(r["verdict"], "PASS")
        self.assertTrue(r["position_ok"])
        self.assertTrue(r["depth_ok"])
        self.assertEqual(r["combination_of"], ["(15)", "(16)"])
        self.assertEqual(r["honeycomb_v_mins"], self.r15["v_mins"])
        self.assertEqual(r["square_v_mins"], self.r16["v_mins"])

    def test_claim_18_decoherence_spot_check(self):
        r = self.r18
        means = r["sweep"]["mean_v"]
        expect = (r["v_sigma_0.5"] <= r["bar_v05"]
                  and r["v_sigma_0.5"] <= r["v_sigma_0"] - r["bar_drop"]
                  and means[2] < r["v_sigma_0"]
                  and r["bar_plateau"][0] <= r["v_sigma_1.0"]
                  <= r["bar_plateau"][1])
        self.assertEqual(r["verdict"], "PASS" if expect else "FAIL")
        self.assertEqual(r["verdict"], "PASS")
        # The plateau: V(1.0) is not below V(0.5) by much.
        self.assertLess(abs(r["v_sigma_1.0"] - r["v_sigma_0.5"]), 0.1)
        # Point estimate: straight + 1-turn square pair at tau = 0.95.
        self.assertAlmostEqual(r["v_sigma_0"], 0.7072, places=4)

    def test_tau_decoherence_sweep_baseline_is_point_estimate(self):
        pair = lab._square_decoherence_pair_tau(0.95)
        sweep = lab._decoherence_means([0.0], amplitudes=pair)
        self.assertAlmostEqual(sweep["mean_v"][0],
                               sp.visibility(pair), places=12)
        self.assertAlmostEqual(sp.visibility(pair), 0.7072, places=4)

    def test_vmin_near_analytic(self):
        # Frozen-seed means sit near (slightly above, disorder lifts
        # a near-cancellation) the analytic no-disorder values.
        for tau, analytic in ANALYTIC_HC_VMIN.items():
            self.assertAlmostEqual(self.r15["v_mins"][tau], analytic,
                                   delta=0.08)
        for tau, analytic in ANALYTIC_SQ_VMIN.items():
            self.assertAlmostEqual(self.r16["v_mins"][tau], analytic,
                                   delta=0.08)


if __name__ == "__main__":
    unittest.main()
