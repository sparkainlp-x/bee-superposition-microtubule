# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""Bee superposition on a microtubule map: wave-function superposition
on a hexagonal honeycomb lattice, linked by an explicit lattice
mapping to a 13-protofilament microtubule cylinder.

CLASSICAL wave toy, stdlib only. Complex amplitudes are a model,
not quantum mechanics. No claim about consciousness, Orch OR, or
coherence in a living brain is made anywhere in this package; the
microtubule link is a geometric mapping analogy, and the honeycomb
is bee geometry, not tubulin geometry.
"""

from __future__ import annotations

from . import honeycomb, lab, microtubule, superposition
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
    "superposition",
    "transmission",
    "visibility",
]
