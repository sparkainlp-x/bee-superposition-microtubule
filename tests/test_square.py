# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the square lattice (v0.1.1): geometry, paths, the
per-link law with PHASE_PER_TURN = pi/2, and the hand-recomputed
visibility rows of the discriminating curve."""
import cmath
import math
import random
import unittest

from bee_superposition_microtubule import square as sq
from bee_superposition_microtubule import superposition as sp

H, W, STEPS = 0.5, 6, 6


class TestSquareGeometry(unittest.TestCase):
    def test_four_neighbours_90_deg_steps(self):
        nbs = sq.neighbours(0, 0)
        self.assertEqual(len(nbs), 4)
        self.assertEqual(sq.N_NEIGHBOURS, 4)
        angles = sorted(sq.direction_angle(d) for d in sq.NEIGHBOUR_OFFSETS)
        self.assertEqual(angles, [0.0, 90.0, 180.0, 270.0])

    def test_neighbour_distance_one_and_interior_90(self):
        for c in sq.neighbours(0, 0):
            d = math.hypot(*(a - b for a, b in
                             zip(sq.cell_center(*c), sq.cell_center(0, 0))))
            self.assertAlmostEqual(d, 1.0, places=12)
        self.assertEqual(sq.INTERIOR_ANGLE_DEG, 90.0)
        self.assertEqual(sq.TURN_ANGLE_DEG, 90.0)
        self.assertAlmostEqual(sq.PHASE_PER_TURN, math.pi / 2.0, places=12)

    def test_checkerboard_patch_bipartite(self):
        patch = sq.checkerboard_patch(3)
        self.assertTrue(patch["bipartite"])
        self.assertEqual((patch["n_cells"], patch["even"], patch["odd"]),
                         (9, 5, 4))

    def test_manhattan_distance(self):
        self.assertEqual(sq.manhattan_distance((0, 0), (2, 3)), 5)
        self.assertEqual(sq.manhattan_distance((1, 1), (1, 1)), 0)

    def test_direction_angle_rejects_non_neighbour(self):
        with self.assertRaises(ValueError):
            sq.direction_angle((1, 1))


class TestSquarePaths(unittest.TestCase):
    def test_straight_zero_turns(self):
        p = sq.straight_path((1, 0), STEPS)
        self.assertEqual(sq.turn_count(p), 0)
        self.assertEqual(sq.edge_count(p), STEPS)

    def test_zigzag_five_turns(self):
        p = sq.zigzag_path(STEPS)
        self.assertEqual(sq.turn_count(p), STEPS - 1)

    def test_path_with_turns_exact(self):
        for m in range(6):
            p = sq.path_with_turns(STEPS, m)
            self.assertEqual(sq.turn_count(p), m)
            self.assertEqual(sq.edge_count(p), STEPS)

    def test_path_with_turns_rejects_out_of_range(self):
        with self.assertRaises(ValueError):
            sq.path_with_turns(STEPS, 6)
        with self.assertRaises(ValueError):
            sq.path_with_turns(STEPS, -1)

    def test_zigzag_rejects_non_adjacent_directions(self):
        with self.assertRaises(ValueError):
            sq.zigzag_path(STEPS, (1, 0), (-1, 0))

    def test_barrier_links_centred(self):
        p = sq.straight_path((1, 0), STEPS)
        self.assertEqual(sq.barrier_links(p, W), list(range(0, 6)))
        self.assertEqual(sq.barrier_links(p, 2), [2, 3])


class TestSquareSuperposition(unittest.TestCase):
    def test_transmission_straight_and_one_turn(self):
        p = sq.straight_path((1, 0), STEPS)
        self.assertAlmostEqual(
            sp.transmission(p, H, W, lattice=sq), 0.5 ** 6, places=12)
        one = sq.path_with_turns(STEPS, 1)
        self.assertAlmostEqual(
            sp.transmission(one, H, W, lattice=sq),
            0.8 * 0.5 ** 6, places=12)

    def test_geometric_phase_is_turns_times_pi_over_2(self):
        for m in range(6):
            p = sq.path_with_turns(STEPS, m)
            self.assertAlmostEqual(
                sp.geometric_phase(p, lattice=sq), m * math.pi / 2.0,
                places=12)

    def test_amplitude_magnitude_and_phase(self):
        a = sp.amplitude(sq.straight_path((1, 0), STEPS), H, W, lattice=sq)
        self.assertAlmostEqual(abs(a), math.sqrt(0.5 ** 6), places=12)
        self.assertAlmostEqual(cmath.phase(a), 0.0, places=12)
        z = sp.amplitude(sq.zigzag_path(STEPS), H, W, lattice=sq)
        self.assertAlmostEqual(abs(z), math.sqrt(0.8 ** 5 * 0.5 ** 6),
                               places=12)
        # 5 turns of pi/2 = 5pi/2, i.e. phase pi/2 (mod 2pi).
        self.assertAlmostEqual(cmath.phase(z), math.pi / 2.0, places=12)

    def test_hand_recomputed_visibility_dm1(self):
        # Recomputed by hand from the inputs, not via the helper:
        # a1 = sqrt(0.5^6) = 0.125, phase 0.
        # a2 = sqrt(0.8 * 0.5^6) = 0.111803..., phase pi/2.
        a1 = 0.125
        a2 = math.sqrt(0.0125)
        expected = math.hypot(a1, a2) / (a1 + a2)
        self.assertAlmostEqual(expected, 0.7082, places=4)
        got = sp.superpose([sq.straight_path((1, 0), STEPS),
                            sq.path_with_turns(STEPS, 1)], H, W,
                           lattice=sq)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_hand_recomputed_visibility_dm2_minimum(self):
        # The discriminating row, recomputed by hand: a2 = sqrt(0.64 *
        # 0.5^6) = 0.1, phase pi, so the amplitudes oppose exactly.
        # V = |0.125 - 0.100| / (0.125 + 0.100) = 0.1111.
        a1 = 0.125
        a2 = 0.1
        expected = abs(a1 - a2) / (a1 + a2)
        self.assertAlmostEqual(expected, 0.1111, places=4)
        got = sp.superpose([sq.straight_path((1, 0), STEPS),
                            sq.path_with_turns(STEPS, 2)], H, W,
                           lattice=sq)["visibility"]
        self.assertAlmostEqual(got, expected, places=9)

    def test_visibility_dm4_returns_to_one(self):
        # 4 turns of pi/2 = 2pi: back in phase, V = 1 (no disorder).
        got = sp.superpose([sq.straight_path((1, 0), STEPS),
                            sq.path_with_turns(STEPS, 4)], H, W,
                           lattice=sq)["visibility"]
        self.assertAlmostEqual(got, 1.0, places=12)

    def test_square_uses_square_phase_not_honeycomb_phase(self):
        # The same turn count gives a different phase on the two
        # lattices: pi/2 per turn on the square, pi/3 on the honeycomb.
        p = sq.path_with_turns(STEPS, 1)
        self.assertAlmostEqual(sp.geometric_phase(p, lattice=sq),
                               math.pi / 2.0, places=12)
        from bee_superposition_microtubule import honeycomb as hc
        q = hc.path_with_turns(STEPS, 1)
        self.assertAlmostEqual(sp.geometric_phase(q), math.pi / 3.0,
                               places=12)


if __name__ == "__main__":
    unittest.main()
