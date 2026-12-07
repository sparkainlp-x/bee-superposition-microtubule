# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
# Changelog

## 0.1.0 (2026-12-07)

First release. Wave-function superposition on a hexagonal honeycomb
lattice (the bee's geometry), linked by an explicit lattice mapping
to a 13-protofilament microtubule cylinder. Classical wave toy,
stdlib only.

- Honeycomb lattice (axial coordinates): 6 neighbours per cell at
  60-degree steps, distance sqrt(3); interior angle 120 degrees;
  bipartite vertex lattice (7-cell patch: 24 vertices, 30 edges,
  12/12); Hales least-perimeter order.
- Superposition model reusing bee-geometry-tunneling v0.1.0's
  per-link law exactly (T = tau^m * (1 - h)^w * prod(1 + eps_i),
  tau = 0.8, eps ~ N(0, 0.05) per link, stdlib random draws) and
  extending it with a designed geometric phase (pi/3 per 60-degree
  turn) and visibility V = |sum(A)| / sum(|A|).
- Microtubule mapping: axial paths (straight, 0 turns, 48 nm per
  6 steps) vs helical paths (zigzag, 5 turns per 6 steps, 24 nm
  advance, 3/13 wrap); seam crossings cost one extra turn factor.
- Measured claims (bars frozen in PREREG.md before the final run,
  pilot seed 99, frozen seeds {42, 7, 1234, 2026, 2718}): 7/7 pass,
  47/47 tests pass.
  - (1) geometry PASS (all 8 checks exact).
  - (2) turn-cost PASS: slope -0.2231, expected log(0.8) = -0.2231,
    difference 0.0000, R^2 = 1.0000.
  - (3) superposition-visibility PASS: V(s+s) = 1.0000,
    V(s+z) = 0.8767, gap 0.1233; V strictly decreasing for
    turn-count differences 0..3; full curve 1.000, 0.867, 0.510,
    0.164, 0.535, 0.877 (rises at 4-5: phase wraps past pi).
  - (4) decoherence PASS: mean V = 1.000, 0.985, 0.870, 0.724,
    0.617 for sigma = 0, 0.1, 0.3, 0.5, 1.0; V(0.5) = 0.7238.
  - (5) microtubule-mapping PASS: T_axial / T_helical = 3.05
    (bar >= 2); V_axial - V_helical = 0.1233.
  - (6) parallel-paths PASS: total amplitude 0.125 to 1.500 for
    N = 1..12, V = 1.0000, coherent/incoherent intensity = N.
  - (7) null-control PASS: random-phase mean V = 0.0891 (bar <
    0.15; max single draw 0.2451); shuffled ratio 1.0086.
  - Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}):
    visibility PASS (gap 0.1203), decoherence PASS (V(0.5) =
    0.7238).
- One test bug fixed during the build (exact float equality on
  direction angles; changed to the lab's 1e-9 tolerance). No bar
  was moved after the final run; no threshold was changed.
