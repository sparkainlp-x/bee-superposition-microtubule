# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the superposition model: the per-link law, the complex
amplitudes, visibility, phase noise, and parallel paths."""
import cmath
import math
import random
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import superposition as sp

H, W, STEPS = 0.5, 6, 6


class TestTransmissionLaw(unittest.TestCase):
    def test_straight_no_disorder(self):
        # T = (1 - h)^w = 0.5^6, 0 turns.
        t = sp.transmission(hc.straight_path((1, 0), STEPS), H, W)
        self.assertAlmostEqual(t, 0.5 ** 6, places=12)

    def test_zigzag_no_disorder(self):
        # T = 0.8^5 * 0.5^6, 5 turns.
        t = sp.transmission(hc.zigzag_path(STEPS), H, W)
        self.assertAlmostEqual(t, 0.8 ** 5 * 0.5 ** 6, places=12)

    def test_height_zero_is_noop_and_one_cuts(self):
        p = hc.straight_path((1, 0), STEPS)
        self.assertAlmostEqual(sp.transmission(p, 0.0, W), 1.0, places=12)
        self.assertEqual(sp.transmission(p, 1.0, W), 0.0)

    def test_disorder_is_seeded_and_small(self):
        p = hc.straight_path((1, 0), STEPS)
        t1 = sp.transmission(p, H, W, rng=random.Random(42))
        t2 = sp.transmission(p, H, W, rng=random.Random(42))
        self.assertEqual(t1, t2)
        self.assertAlmostEqual(t1, 0.5 ** 6, delta=0.005)

    def test_extra_turns_cost_tau_each(self):
        p = hc.straight_path((1, 0), STEPS)
        base = sp.transmission(p, H, W)
        one = sp.transmission(p, H, W, extra_turns=1)
        self.assertAlmostEqual(one / base, 0.8, places=12)


class TestAmplitudesAndVisibility(unittest.TestCase):
    def test_amplitude_magnitude_and_phase(self):
        a = sp.amplitude(hc.straight_path((1, 0), STEPS), H, W)
        self.assertAlmostEqual(abs(a), math.sqrt(0.5 ** 6), places=12)
        self.assertAlmostEqual(cmath.phase(a), 0.0, places=12)
        z = sp.amplitude(hc.zigzag_path(STEPS), H, W)
        self.assertAlmostEqual(abs(z), math.sqrt(0.8 ** 5 * 0.5 ** 6), places=12)
        self.assertAlmostEqual(cmath.phase(z), -math.pi / 3.0, places=12)

    def test_geometric_phase_is_turns_times_pi_over_3(self):
        for m in range(6):
            p = hc.path_with_turns(STEPS, m)
            self.assertAlmostEqual(sp.geometric_phase(p), m * math.pi / 3.0,
                                   places=12)

    def test_visibility_in_phase_is_one(self):
        self.assertAlmostEqual(sp.visibility([1 + 0j, 1 + 0j, 2 + 0j]), 1.0)

    def test_visibility_opposite_phase_is_zero(self):
        self.assertAlmostEqual(sp.visibility([1 + 0j, -1 + 0j]), 0.0, places=12)

    def test_visibility_two_equal_paths_is_abs_cos_half_angle(self):
        # V = |cos(dphi/2)| for two equal magnitudes.
        for dphi in (0.0, math.pi / 3, math.pi / 2, math.pi):
            v = sp.visibility([1 + 0j, cmath.exp(1j * dphi)])
            self.assertAlmostEqual(v, abs(math.cos(dphi / 2.0)), places=12)

    def test_visibility_rejects_empty(self):
        with self.assertRaises(ValueError):
            sp.visibility([])

    def test_hand_recomputed_straight_plus_zigzag(self):
        # Recomputed by hand from the inputs, not via the helper:
        # a1 = sqrt(0.5^6) = 0.125, phase 0.
        # a2 = sqrt(0.8^5 * 0.5^6) = sqrt(0.00512) = 0.071554...,
        # phase 5 * 60 deg = 300 deg, cos = 0.5, sin = -sqrt(3)/2.
        a1 = 0.125
        a2 = math.sqrt(0.00512)
        re = a1 + a2 * 0.5
        im = a2 * (-math.sqrt(3.0) / 2.0)
        expected = math.hypot(re, im) / (a1 + a2)
        self.assertAlmostEqual(expected, 0.8766, places=4)
        got = sp.superpose([hc.straight_path((1, 0), STEPS),
                            hc.zigzag_path(STEPS)], H, W)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_superpose_intensity(self):
        r = sp.superpose([hc.straight_path((1, 0), STEPS),
                          hc.straight_path((1, 0), STEPS)], H, W)
        self.assertAlmostEqual(r["visibility"], 1.0)
        self.assertAlmostEqual(r["intensity"], 4 * 0.5 ** 6, places=12)
        self.assertAlmostEqual(r["incoherent_intensity"], 2 * 0.5 ** 6,
                               places=12)


class TestPhaseNoiseAndParallel(unittest.TestCase):
    def test_noise_sigma_zero_is_point_estimate(self):
        # Sweep-wiring check: at sigma = 0 the noisy visibility equals
        # the plain visibility.
        amps = [1 + 0j, 1 + 0j]
        rng = random.Random(99)
        self.assertAlmostEqual(sp.noisy_visibility(amps, 0.0, rng),
                               sp.visibility(amps), places=12)

    def test_noise_lowers_visibility_with_sigma(self):
        # Direction check on a fixed draw: larger sigma -> lower mean V.
        amps = [1 + 0j, 1 + 0j]
        means = []
        for sigma in (0.1, 0.5, 1.0):
            rng = random.Random(99)
            vs = [sp.noisy_visibility(amps, sigma, rng) for _ in range(2000)]
            means.append(sum(vs) / len(vs))
        self.assertGreater(means[0], means[1])
        self.assertGreater(means[1], means[2])

    def test_parallel_total(self):
        a = 0.125 + 0j
        for n in (1, 2, 3, 4, 6, 12):
            r = sp.parallel_total(n, a)
            self.assertAlmostEqual(abs(r["total_amplitude"]), n * 0.125,
                                   places=12)
            self.assertAlmostEqual(r["total_intensity"] / r["incoherent_intensity"],
                                   n, places=9)
            self.assertAlmostEqual(r["visibility"], 1.0, places=12)


if __name__ == "__main__":
    unittest.main()
