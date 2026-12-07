# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the honeycomb geometry and the paths through it."""
import math
import unittest

from bee_superposition_microtubule import honeycomb as hc


class TestHoneycombGeometry(unittest.TestCase):
    def test_six_neighbours_at_60_degrees(self):
        nbs = hc.neighbours(0, 0)
        self.assertEqual(len(nbs), 6)
        angles = sorted(hc.direction_angle(d) for d in hc.NEIGHBOUR_OFFSETS)
        expected = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
        for a, e in zip(angles, expected):
            self.assertAlmostEqual(a, e, places=9)

    def test_neighbour_distance_sqrt3(self):
        for c in hc.neighbours(0, 0):
            dx, dy = hc.cell_center(*c)
            self.assertAlmostEqual(math.hypot(dx, dy), math.sqrt(3.0), places=12)

    def test_interior_angle_120(self):
        self.assertEqual(hc.INTERIOR_ANGLE_DEG, 120.0)
        self.assertEqual(hc.TURN_ANGLE_DEG, 60.0)

    def test_vertex_patch_bipartite_24_30_12_12(self):
        patch = hc.vertex_patch()
        self.assertTrue(patch["bipartite"])
        self.assertEqual((patch["n_vertices"], patch["n_edges"]), (24, 30))
        self.assertEqual((len(patch["A"]), len(patch["B"])), (12, 12))

    def test_hales_perimeter_order(self):
        per = {s: hc.tile_perimeter(s) for s in ("hexagon", "square", "triangle")}
        self.assertAlmostEqual(per["hexagon"], 3.7224, places=4)
        self.assertAlmostEqual(per["square"], 4.0000, places=4)
        self.assertAlmostEqual(per["triangle"], 4.5590, places=4)
        self.assertLess(per["hexagon"], per["square"])
        self.assertLess(per["square"], per["triangle"])

    def test_tile_perimeter_rejects_nonpositive_area(self):
        with self.assertRaises(ValueError):
            hc.tile_perimeter("hexagon", 0.0)
        with self.assertRaises(ValueError):
            hc.tile_perimeter("circle")


class TestPaths(unittest.TestCase):
    def test_straight_path_zero_turns(self):
        p = hc.straight_path((1, 0), 6)
        self.assertEqual(hc.edge_count(p), 6)
        self.assertEqual(hc.turn_count(p), 0)

    def test_zigzag_path_five_turns(self):
        p = hc.zigzag_path(6)
        self.assertEqual(hc.edge_count(p), 6)
        self.assertEqual(hc.turn_count(p), 5)

    def test_zigzag_equals_path_with_turns_5(self):
        self.assertEqual(hc.zigzag_path(6), hc.path_with_turns(6, 5))

    def test_path_with_turns_counts(self):
        for m in range(6):
            self.assertEqual(hc.turn_count(hc.path_with_turns(6, m)), m)

    def test_barrier_links_centred(self):
        p = hc.straight_path((1, 0), 6)
        self.assertEqual(hc.barrier_links(p, 6), [0, 1, 2, 3, 4, 5])
        self.assertEqual(hc.barrier_links(p, 2), [2, 3])
        self.assertEqual(hc.barrier_links(p, 0), [])

    def test_hex_distance(self):
        self.assertEqual(hc.hex_distance((0, 0), (1, 0)), 1)
        self.assertEqual(hc.hex_distance((0, 0), (2, -1)), 2)


if __name__ == "__main__":
    unittest.main()
