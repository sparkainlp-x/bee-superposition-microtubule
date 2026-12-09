# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Bee superposition on a microtubule map: wave-function superposition
on a hexagonal honeycomb lattice, linked by an explicit lattice
mapping to a 13-protofilament microtubule cylinder; v0.1.1 adds the
same superposition on a square lattice as a discriminating test of
the phase rule (the wrap moves with the lattice angle: minimum at
dm = 2, return at dm = 4, vs 3 and 6 on the honeycomb); v0.1.2 sweeps
the turn cost tau in {0.6, 0.8, 0.95} on both lattices and separates
the two jobs of a turn -- the visibility minimum stays put (dm = 3
honeycomb, dm = 2 square) while its depth moves with tau; v0.1.3
sweeps the barrier height h in {0.0, 0.25, 0.5, 0.75} on both
lattices -- the minimum stays put AND its depth stays put (V_min is
h-invariant, because (1 - h)^w is common to both paths and cancels
in the visibility ratio) while absolute transmission falls as
(1 - h)^6.

CLASSICAL wave toy, stdlib only. Complex amplitudes are a model,
not quantum mechanics. No claim about consciousness, Orch OR, or
coherence in a living brain is made anywhere in this package; the
microtubule link is a geometric mapping analogy, and the honeycomb
is bee geometry, not tubulin geometry. The square lattice is a
geometry test only, not a microtubule claim.
"""

from __future__ import annotations

from . import honeycomb, lab, microtubule, square, superposition
from .lab import evaluate_all, repeat_headline, report
from .superposition import amplitude, transmission, visibility

__all__ = [
    "amplitude",
    "evaluate_all",
    "honeycomb",
    "lab",
    "microtubule",
    "repeat_headline",
    "report",
    "square",
    "superposition",
    "transmission",
    "visibility",
]
