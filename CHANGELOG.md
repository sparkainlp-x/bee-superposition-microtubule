# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
# Changelog

## 0.1.2 (2026-12-07)

The turn-cost (tau) sweep: tau in {0.6, 0.8, 0.95} on BOTH
lattices, separating the two jobs of a turn -- cutting
transmission (magnitude, set by tau) from rotating the phase
(set by the turn angle). Measured claims (bars frozen in the
PREREG.md v0.1.2 addendum before the final run, pilot seed 99,
frozen seeds {42, 7, 1234, 2026, 2718}): 18/18 pass, 94/94 tests
pass. Claims (1)–(13) unchanged and still passing, reproduced
exactly at the default tau = 0.8.

- `superposition.py` generalised with a `tau` parameter (default
  0.8; `transmission`, `amplitude`, `superpose`); `lab.py`
  extended with claims (14)–(18); new `tests/test_tau_sweep.py`.
- (14) tau-turn-cost PASS: all 6 fits exact -- slopes -0.5108,
  -0.2231, -0.0513 = log(tau) on both lattices, R^2 = 1.0000
  (exact because the disorder factor is the same for every turn
  count and cancels in the fit).
- (15) tau-honeycomb-visibility PASS: argmin = 3 at every tau;
  V_min = 0.3633 / 0.1639 / 0.0453 (analytic 0.3654 / 0.1658 /
  0.0385); gaps 0.1994 (bar >= 0.10) and 0.1185 (bar >= 0.05);
  return V(dm = 6) = 1.0000 at every tau.
- (16) tau-square-visibility PASS: argmin = 2 at every tau;
  V_min = 0.2480 / 0.1093 / 0.0411 (analytic 0.2500 / 0.1111 /
  0.0256); gaps 0.1387 (bar >= 0.05) and 0.0681 (bar >= 0.03);
  return V(dm = 4) = 1.0000 at every tau.
- (17) tau-separation PASS: position stays put (honeycomb argmins
  3, square argmins 2, at every tau) while depth moves (V_min
  ordering on both lattices). THE TWO JOBS OF A TURN SEPARATE:
  position is set by phase, depth by tau. Combination of claims
  (15) and (16), not an independent measurement.
- (18) tau-decoherence PASS (square straight + 1-turn pair at
  tau = 0.95): mean V = 0.707, 0.706, 0.664, 0.645, 0.636 for
  sigma = 0, 0.1, 0.3, 0.5, 1.0 (analytic quadrature 0.7072,
  0.6966, 0.6466, 0.6371, 0.6369); V(0.5) = 0.6446 (bar <= 0.68,
  distance 0.0354; drop 0.0626, bar >= 0.03, distance 0.0326);
  V(1.0) = 0.6358 inside the plateau band [0.55, 0.72].
- Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}): tau
  honeycomb V_min 0.3984 / 0.2034 / 0.0773 (spreads 0.0351,
  0.0395, 0.0320), tau square V_min 0.2860 / 0.1494 / 0.0646
  (spreads 0.0380, 0.0401, 0.0235); argmins stay put at every
  tau; tau decoherence V(0.5) = 0.645 (spread 0.0006). V_min at
  tau = 0.95 is a near-cancellation and the least stable number
  in the package (frozen-seed values sit above the analytic ones,
  second-seed values higher still); the verdicts are unchanged
  and the numbers are reported, not hidden.
- No bar was moved after the final run; no threshold was changed.

## 0.1.1 (2026-12-07)

The square-lattice test: the same superposition on a square lattice
(4 neighbours, 90-degree steps, PHASE_PER_TURN = pi/2). The phase
rule of the toy is "the turn angle itself", so the visibility wrap
must move with the lattice angle. Measured claims (bars frozen in
the PREREG.md v0.1.1 addendum before the final run, pilot seed 99,
frozen seeds {42, 7, 1234, 2026, 2718}): 13/13 pass, 72/72 tests
pass. Claims (1)–(7) unchanged and still passing.

- New module `square.py` (square lattice, paths, checkerboard
  patch); `superposition.py` generalised with a `lattice`
  parameter (honeycomb default; existing calls unchanged).
- (8) square-geometry PASS (all 7 checks exact).
- (9) square-turn-cost PASS: slope -0.2231, expected log(0.8) =
  -0.2231, R^2 = 1.0000 (same law as claim 2).
- (10) square-visibility PASS: curve dm 0..4 = 1.000, 0.709, 0.109,
  0.717, 1.000 (analytic no-disorder curve 1.0000, 0.7082, 0.1111,
  0.7168, 1.0000); V falls strictly 0..2, rises strictly 2..4;
  V(dm = 2) = 0.1093 (bar <= 0.30, distance 0.1907).
- (11) lattice-comparison PASS: argmin square = 2, argmin honeycomb
  = 3; V square return dm = 4 = 1.0000, V honeycomb return dm = 6
  = 1.0000 (bar |V - 1| <= 1e-6). THE WRAP MOVED WITH THE LATTICE
  ANGLE: 2/4 on the square vs 3/6 on the honeycomb. The wrap is
  geometry, not a honeycomb artefact; the phase rule survives its
  discriminating test.
- (12) square-decoherence PASS: mean V = 0.708, 0.707, 0.667, 0.648,
  0.639 for sigma = 0, 0.1, 0.3, 0.5, 1.0 (straight + 1-turn pair);
  V(0.5) = 0.6481 (bar <= 0.68, distance 0.0319; drop from V(0) =
  0.0601, bar >= 0.04, distance 0.0201); V(1.0) = 0.6391 inside the
  plateau band [0.55, 0.72] -- V falls, then plateaus near 0.64
  exactly as the analytic expectation predicts (0.6406 at sigma =
  0.5, 0.6404 at sigma = 1.0), not a fall to zero.
- (13) square-null-control PASS: random-phase mean V = 0.0891
  (bar < 0.15); shuffled square turn-count ratio = 1.0086.
  Post-run note: the shuffled half replicates claim (7b) exactly
  (1.0086), because transmission depends only on turn count and
  the same seeded draw sequences are used -- it is a replication,
  not an independent measurement, like the random-phase half.
- Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}): square
  visibility PASS (curve 1.000, 0.711, 0.149, 0.722, 1.000;
  V(dm = 2) = 0.1494, spread 0.0401 vs frozen 0.1093 -- V(2) is a
  near-cancellation, so disorder moves it more than the other
  curve points; the verdict is unchanged); square decoherence PASS
  (V(0.5) = 0.6486, spread 0.0004).
- No bar was moved after the final run; no threshold was changed.
  One test bug class was avoided by the v0.1.0 fix (1e-9 tolerance
  on direction angles); no new bug was found.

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
