# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the microtubule mapping (a geometric analogy, not a
claim about real tubulin)."""
import unittest

from bee_superposition_microtubule import honeycomb as hc
from bee_superposition_microtubule import microtubule as mt
from bee_superposition_microtubule import superposition as sp

H, W, STEPS = 0.5, 6, 6


class TestMappingFacts(unittest.TestCase):
    def test_constants(self):
        self.assertEqual(mt.PROTOFILAMENTS, 13)
        self.assertEqual(mt.DIMER_NM, 8.0)

    def test_axial_is_straight_helical_is_zigzag(self):
        self.assertEqual(hc.turn_count(mt.axial_path(STEPS)), 0)
        self.assertEqual(hc.turn_count(mt.helical_path(STEPS)), 5)
        self.assertEqual(mt.axial_path(STEPS), hc.straight_path((1, 0), STEPS))
        self.assertEqual(mt.helical_path(STEPS), hc.zigzag_path(STEPS))

    def test_advances_in_nm(self):
        self.assertEqual(mt.axial_advance_nm(6), 48.0)
        self.assertEqual(mt.helical_advance_nm(6), 24.0)
        self.assertEqual(mt.sideways_steps(6), 3)
        self.assertEqual(mt.helical_advance_nm(26), 104.0)

    def test_seam_crossings(self):
        self.assertEqual(mt.seam_crossings(mt.helical_path(6)), 0)
        self.assertEqual(mt.seam_crossings(mt.helical_path(26)), 1)
        self.assertEqual(mt.seam_crossings(mt.helical_path(52)), 2)

    def test_effective_turns_include_seam(self):
        p26 = mt.helical_path(26)
        self.assertEqual(hc.turn_count(p26), 25)
        self.assertEqual(mt.effective_turns(p26), 26)
        self.assertEqual(mt.effective_turns(mt.helical_path(6)), 5)

    def test_axial_helical_ratio_is_tau_to_minus_5_no_disorder(self):
        # No disorder: T_axial / T_helical = 0.8^-5 exactly.
        ta = mt.microtubule_transmission(mt.axial_path(STEPS), H, W)
        th = mt.microtubule_transmission(mt.helical_path(STEPS), H, W)
        self.assertAlmostEqual(ta / th, 0.8 ** -5, places=9)
        self.assertGreater(ta / th, 2.0)

    def test_seam_costs_one_turn_factor(self):
        p26 = mt.helical_path(26)
        plain = sp.transmission(p26, H, W)
        with_seam = mt.microtubule_transmission(p26, H, W)
        self.assertAlmostEqual(with_seam / plain, 0.8, places=12)

    def test_describe_mapping(self):
        d = mt.describe_mapping()
        self.assertEqual(d["protofilaments"], 13)
        self.assertEqual(d["axial_advance_nm_6"], 48.0)
        self.assertEqual(d["helical_advance_nm_6"], 24.0)
        self.assertEqual(d["full_wrap_steps"], 26)
        self.assertEqual(d["full_wrap_advance_nm"], 104.0)
        self.assertEqual(d["seam_crossings_full_wrap"], 1)


if __name__ == "__main__":
    unittest.main()
