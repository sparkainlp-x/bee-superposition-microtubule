# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
# Bee Superposition on a Microtubule Map

**CLASSICAL wave toy, stdlib only. No claim about physical reality,
no claim about consciousness, Orch OR, or coherence in a living
brain. No headline claim is emitted beyond the measured table.**

Wave-function superposition on a hexagonal honeycomb lattice — the
bee's geometry — linked by an explicit lattice mapping to a
13-protofilament microtubule cylinder. Each path through the
honeycomb contributes one complex amplitude; the amplitudes
interfere, and the interference visibility is what is measured.

v0.1.1 adds the same superposition on a SQUARE lattice (4
neighbours, 90-degree steps, phase pi/2 per turn) as a
discriminating test of the phase rule: if the visibility wrap
moves with the lattice angle, the wrap is geometry, not a
honeycomb artefact. It moved: minimum at dm = 2 and return at
dm = 4 on the square, vs 3 and 6 on the honeycomb.

v0.1.2 sweeps the turn cost tau in {0.6, 0.8, 0.95} on BOTH
lattices, separating the two jobs of a turn: the visibility
minimum STAYS PUT (dm = 3 honeycomb, dm = 2 square, at every tau)
while its DEPTH MOVES with tau (honeycomb V_min 0.363 / 0.164 /
0.045, square V_min 0.248 / 0.109 / 0.041). Position is set by
phase (the turn angle); depth is set by tau (the magnitude).

## The model

A path is a sequence of honeycomb cells, each step crossing one
shared hexagon edge. The transmission of a path reuses the
bee-geometry-tunneling v0.1.0 per-link law exactly:

    T = tau^m * (1 - h)^w * prod(1 + eps_i)

where m is the number of 60-degree turns (each costs a factor
tau = 0.8, through the hexagon's 120-degree corner), w is the
number of barrier links, h is the barrier height, and eps_i ~
N(0, 0.05) is a small per-link disorder, drawn per frozen seed
from stdlib `random.Random` (so the jitter realisations differ
from the earlier package's NumPy draws; the law is the same).
At h = 0 the barrier is a no-op; at h = 1 the chain is cut.

A path contributes a complex amplitude

    A = sqrt(T) * exp(i * phi),   phi = m * pi/3,

where phi is a DESIGNED geometric phase: each 60-degree turn
rotates the wave's direction by 60 degrees, and the phase
assigned is the turn angle itself. It is a design choice of this
toy, not a measured physical constant — exactly as tau = 0.8 is
a designed parameter.

Interference visibility, defined once and used everywhere:

    V = |sum(A_j)| / sum(|A_j|),   0 <= V <= 1.

V = 1 when all paths are in phase; V = 0 on exact cancellation.
For two equal-magnitude paths with phase difference dphi,
V = |cos(dphi / 2)|. Because phi = m * pi/3, V is periodic in
the turn-count difference: it falls as the difference grows from
0 to 3 turns (phase difference 0 to pi), then rises again as the
phase wraps past pi. That wrap is a measured property of this
toy (see claim 3).

On the square lattice (v0.1.1, square.py) the same rule gives
phi = m * pi/2 per 90-degree turn, so the minimum moves to
turn-count difference 2 and the return to difference 4 (see
claims 10 and 11). The phase rule is "the turn angle itself",
so it moves with the lattice angle -- and the measurement
confirms it does.

Phase noise (decoherence in the toy): each link of a path adds
an independent Gaussian phase jitter delta ~ N(0, sigma) radians;
a path's phase noise is the sum over its 6 links. Noise is
applied to the phase only, never to the magnitude.

## The microtubule mapping (geometric analogy only)

- A microtubule is a hollow cylinder of 13 protofilaments, each
  a chain of tubulin dimers spaced 8 nm apart, with ONE seam
  where the lattice closes on itself.
- An AXIAL path runs along one protofilament: straight, 0 turns.
  A 6-step axial path advances 48 nm.
- A HELICAL path wraps around the cylinder: it alternates an
  axial step with a sideways step to the next protofilament (the
  honeycomb zigzag). A 6-step helical path advances 24 nm and
  wraps 3/13 of the cylinder. A full wrap takes 26 steps,
  advances 104 nm, and crosses the seam once.
- The SEAM: crossing from protofilament 12 back to 0 costs one
  extra 60-degree turn factor (a designed rule of this toy).

Microtubules are NOT honeycomb. Tubulin dimers are not hexagon
cells; the honeycomb is bee geometry, used here as a lattice on
which to run a wave toy. The axial-vs-helical comparison is a
geometric statement about turns on a lattice, not a measurement
of any real microtubule.

## Measured claims (v0.1.0)

Bars frozen before evaluation (see PREREG.md; pilot seed 99).
Frozen seeds {42, 7, 1234, 2026, 2718}. Fixed settings: barrier
height h = 0.5, barrier width w = 6 links, path length 6 steps.
47/47 tests pass. **7/7 claims pass.**

| Claim | Result |
|---|---|
| (1) Geometry: 6 neighbours, 60° steps, distance √3, 120°, vertex patch bipartite 24v/30e 12/12, Hales order | **PASS** — all 8 checks exact; perimeters hex 3.7224 < square 4.0000 < triangle 4.5590 |
| (2) Turn cost: log T linear in turns, slope = log(0.8) | **PASS** — slope −0.2231, expected −0.2231, difference 0.0000, R² = 1.0000 (bars: \|slope − expected\| ≤ 0.05, R² ≥ 0.90) |
| (3) Superposition visibility: V(s+s) > V(s+z); V falls as turn-count difference grows 0..3 | **PASS** — V(s+s) = 1.0000, V(s+z) = 0.8767, gap 0.1233 (bar ≥ 0.05, distance 0.0733); V strictly decreasing for differences 0, 1, 2, 3. Full curve for differences 0..5: 1.000, 0.867, 0.510, 0.164, 0.535, 0.877 — V rises again at 4–5: the phase wraps past pi |
| (4) Decoherence: mean V falls as phase-noise sigma grows | **PASS** — mean V = 1.000, 0.985, 0.870, 0.724, 0.617 for sigma = 0, 0.1, 0.3, 0.5, 1.0; strictly falling; V(0.5) = 0.7238 (bar ≤ 0.85, distance 0.1262); 400 draws per frozen seed |
| (5) Microtubule mapping: axial transmits ≥ 2× helical; helical visibility < axial visibility | **PASS** — T_axial = 0.01615 (0 turns), T_helical = 0.00529 (5 turns), ratio 3.05 (bar ≥ 2.0, distance 1.05; exactly 0.8^−5, because both paths share the same per-seed disorder draws); V_axial = 1.0000, V_helical = 0.8767, gap 0.1233 (bar ≥ 0.05). The visibility half is claim (3) restated under the mapping, not an independent measurement |
| (6) Parallel paths: total amplitude grows with N, V stays ≤ 1 | **PASS** — total amplitude 0.125, 0.250, 0.375, 0.500, 0.750, 1.500 for N = 1, 2, 3, 4, 6, 12 (strictly increasing); V = 1.0000 for all N; coherent/incoherent intensity = N exactly |
| (7) Null control: random phases give V near 0; shuffled lattice gives no advantage | **PASS** — random-phase mean V = 0.0891 over 100 paths (bar < 0.15, distance 0.0609; max single draw 0.2451, reported honestly); shuffled turn-count ratio of means = 1.0086 (bar [0.8, 1.25], distance 0.2086 to the nearest bar) |

### Second-seed repeat (headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- Visibility: **PASS** — gap 0.1203 (frozen-seed gap 0.1233, spread 0.0030); curve 1.000, 0.867, 0.517, 0.203, 0.548, 0.880.
- Decoherence: **PASS** — mean V = 1.000, 0.985, 0.871, 0.724, 0.637 (frozen-seed V(0.5) 0.7238, spread 0.0000 at sigma = 0.5).

## Measured claims (v0.1.1) — the square-lattice test

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same frozen seeds {42, 7, 1234, 2026, 2718}, same
settings h = 0.5, w = 6, path length 6 steps. 72/72 tests pass.
**13/13 claims pass** (claims 1–7 above unchanged and still
passing).

| Claim | Result |
|---|---|
| (8) Square geometry: 4 neighbours, 90° steps, distance 1, 90°, checkerboard bipartite 9 cells 5/4, square perimeter 4.0000 | **PASS** — all 7 checks exact |
| (9) Square turn cost: log T linear in turns, slope = log(0.8) | **PASS** — slope −0.2231, expected −0.2231, difference 0.0000, R² = 1.0000 (bars: \|slope − expected\| ≤ 0.05, R² ≥ 0.90) |
| (10) Square visibility: V falls dm 0..2, rises dm 2..4; minimum at dm = 2, return at dm = 4 | **PASS** — curve dm 0..4: 1.000, 0.709, 0.109, 0.717, 1.000 (analytic no-disorder curve 1.0000, 0.7082, 0.1111, 0.7168, 1.0000); V(dm = 2) = 0.1093 (bar ≤ 0.30, distance 0.1907); \|V(dm = 4) − 1\| = 0.00 (bar ≤ 1e-6) |
| (11) Lattice comparison: wrap moves with the lattice angle | **PASS** — argmin square = 2, argmin honeycomb = 3; V square return dm = 4 = 1.0000, V honeycomb return dm = 6 = 1.0000 (bar \|V − 1\| ≤ 1e-6) |
| (12) Square decoherence: mean V falls from 0.7082, then plateaus near 0.64 | **PASS** — mean V = 0.708, 0.707, 0.667, 0.648, 0.639 for sigma = 0, 0.1, 0.3, 0.5, 1.0 (straight + 1-turn pair); V(0.5) = 0.6481 (bar ≤ 0.68, distance 0.0319; drop from V(0) = 0.0601, bar ≥ 0.04, distance 0.0201); V(1.0) = 0.6391 inside plateau band [0.55, 0.72] |
| (13) Square null control: random phases V near 0; shuffled square turn counts no advantage | **PASS** — random-phase mean V = 0.0891 (bar < 0.15, distance 0.0609; max single draw 0.2451); shuffled ratio = 1.0086 (bar [0.8, 1.25], distance 0.2086). Post-run note: the shuffled half replicates claim (7b) exactly, because transmission depends only on turn count and the same seeded draw sequences are used — a replication, not an independent measurement, like the random-phase half |

### Second-seed repeat (square headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- Square visibility: **PASS** — curve 1.000, 0.711, 0.149, 0.722, 1.000; V(dm = 2) = 0.1494 (frozen-seed 0.1093, spread 0.0401 — V(2) is a near-cancellation, so disorder moves it more than the other curve points; the verdict is unchanged).
- Square decoherence: **PASS** — mean V = 0.708, 0.699, 0.654, 0.649, 0.641 (frozen-seed V(0.5) 0.6481, spread 0.0004).

## Measured claims (v0.1.2) — the turn-cost (tau) sweep

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same frozen seeds {42, 7, 1234, 2026, 2718}, same
settings h = 0.5, w = 6, path length 6 steps (7 steps only for the
honeycomb return at dm = 6, as in claim 11). 94/94 tests pass.
**18/18 claims pass** (claims 1–13 above unchanged and still
passing, reproduced exactly at the default tau = 0.8).

| Claim | Result |
|---|---|
| (14) Tau-sweep turn cost: slope = log(tau) for tau in {0.6, 0.8, 0.95}, both lattices | **PASS** — all 6 fits exact: honeycomb slopes −0.5108, −0.2231, −0.0513; square slopes −0.5108, −0.2231, −0.0513 (expected log(tau) each; R² = 1.0000; bars: \|slope − log(tau)\| ≤ 0.05, R² ≥ 0.90). Exact because the disorder factor is the same for every turn count and cancels in the fit |
| (15) Tau-sweep honeycomb visibility: minimum stays at dm = 3, depth deepens as tau rises | **PASS** — curves dm 0..5: tau = 0.6: 1.000, 0.869, 0.545, 0.363, 0.644, 0.911; tau = 0.8: 1.000, 0.867, 0.510, 0.164, 0.535, 0.877; tau = 0.95: 1.000, 0.866, 0.502, 0.045, 0.503, 0.867. Argmin = 3 at every tau; V_min = 0.3633 / 0.1639 / 0.0453 (analytic no-disorder 0.3654 / 0.1658 / 0.0385; bands [0.22, 0.50] / [0.08, 0.28] / [0.00, 0.15]); gaps 0.1994 (bar ≥ 0.10, distance 0.0994) and 0.1185 (bar ≥ 0.05, distance 0.0685); return V(dm = 6) = 1.0000 at every tau (bar \|V − 1\| ≤ 1e-6) |
| (16) Tau-sweep square visibility: minimum stays at dm = 2, depth deepens as tau rises | **PASS** — curves dm 0..4: tau = 0.6: 1.000, 0.713, 0.248, 0.753, 1.000; tau = 0.8: 1.000, 0.709, 0.109, 0.717, 1.000; tau = 0.95: 1.000, 0.708, 0.041, 0.708, 1.000. Argmin = 2 at every tau; V_min = 0.2480 / 0.1093 / 0.0411 (analytic 0.2500 / 0.1111 / 0.0256; bands [0.12, 0.40] / [0.03, 0.22] / [0.00, 0.12]); gaps 0.1387 (bar ≥ 0.05, distance 0.0887) and 0.0681 (bar ≥ 0.03, distance 0.0381); return V(dm = 4) = 1.0000 at every tau (bar \|V − 1\| ≤ 1e-6) |
| (17) Separation: position stays put while depth moves | **PASS** — honeycomb argmins {0.6: 3, 0.8: 3, 0.95: 3}, square argmins {0.6: 2, 0.8: 2, 0.95: 2}; V_min ordering holds on both lattices. This claim COMBINES claims (15) and (16); it is not an independent measurement, stated as such |
| (18) Decoherence spot-check at tau = 0.95 (square, straight + 1-turn pair) | **PASS** — mean V = 0.707, 0.706, 0.664, 0.645, 0.636 for sigma = 0, 0.1, 0.3, 0.5, 1.0 (analytic quadrature 0.7072, 0.6966, 0.6466, 0.6371, 0.6369); V(0.5) = 0.6446 (bar ≤ 0.68, distance 0.0354; drop from V(0) = 0.0626, bar ≥ 0.03, distance 0.0326); V(1.0) = 0.6358 inside plateau band [0.55, 0.72] — falls, then plateaus near 0.64, as predicted. A honeycomb straight + straight pair was NOT used: both its paths have m = 0, so tau does not enter it at all |

### Second-seed repeat (tau headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- Tau honeycomb visibility: **PASS** — V_min per tau 0.3984 / 0.2034 / 0.0773 (frozen-seed 0.3633 / 0.1639 / 0.0453; spreads 0.0351, 0.0395, 0.0320); argmins 3 at every tau; gaps 0.1951 and 0.1260, still above the bars.
- Tau square visibility: **PASS** — V_min per tau 0.2860 / 0.1494 / 0.0646 (frozen-seed 0.2480 / 0.1093 / 0.0411; spreads 0.0380, 0.0401, 0.0235); argmins 2 at every tau; gaps 0.1366 and 0.0848, still above the bars.
- Tau decoherence: **PASS** — mean V = 0.707, 0.697, 0.651, 0.645, 0.637 (frozen-seed V(0.5) 0.6446, spread 0.0006).
- Note: V_min is a near-cancellation, so disorder lifts it above the analytic value on every seed (frozen-seed honeycomb tau = 0.95: 0.0453 vs analytic 0.0385; square tau = 0.95: 0.0411 vs analytic 0.0256) and the second-seed values sit higher still. The verdicts are unchanged — the bands and gap bars were set wide enough to hold this — but V_min at tau = 0.95 is the least stable number in the package, reported, not hidden.

## The reading in one sentence (v0.1.2)

**The minimum stayed put while its depth moved: at every tau the
minimum is at dm = 3 on the honeycomb and dm = 2 on the square
(position set by phase, the turn angle), while V_min deepens from
0.36 to 0.05 (honeycomb) and 0.25 to 0.04 (square) as tau rises
from 0.6 to 0.95 (depth set by magnitude) — so the two jobs of a
turn separate cleanly.**

## The reading in one sentence (v0.1.1)

**The wrap moved with the lattice angle — minimum at dm = 2 and
return at dm = 4 on the square, vs 3 and 6 on the honeycomb — so
the interference wrap is geometry, not a honeycomb artefact, and
the phase rule ("the turn angle itself") survives its
discriminating test.**

## The reading in one sentence

**On a honeycomb, turns do two things at once: each 60-degree
turn cuts transmission by a factor 0.8 and rotates the wave's
phase by 60 degrees, so a zigzag path both arrives weaker and
interferes worse than a straight one — until the phase wraps
past half a cycle and the interference comes back.**

## Run it

```bash
make test    # 94 tests, stdlib unittest
make run     # full claim table, with the second-seed repeat
```

Requires Python ≥ 3.10. Stdlib only — no NumPy, no network.

## Files

- `bee_superposition_microtubule/honeycomb.py` — the hexagonal lattice (cells, neighbours, vertex patch, Hales perimeters) and the paths through it (straight, zigzag, fixed-turn-count).
- `bee_superposition_microtubule/square.py` — the square lattice (v0.1.1): 4 neighbours at 90-degree steps, checkerboard patch, same path shapes; the discriminating geometry test.
- `bee_superposition_microtubule/superposition.py` — the per-link transmission law, complex amplitudes, visibility, phase noise, parallel paths. Takes a `lattice` parameter (honeycomb by default); the phase per turn is the lattice's own (pi/3 honeycomb, pi/2 square). Since v0.1.2 it also takes a `tau` parameter (default 0.8, the turn-cost factor); the v0.1.2 sweep runs tau in {0.6, 0.8, 0.95} on both lattices.
- `bee_superposition_microtubule/microtubule.py` — the 13-protofilament cylinder mapping: axial and helical paths, dimer advances, seam crossings.
- `bee_superposition_microtubule/lab.py` — the measured claims (1)–(7), (8)–(13) and (14)–(18), and the second-seed repeat.
- `PREREG.md` — the preregistration: claims, bars, pilot seed, directions, written before each final run (v0.1.1 and v0.1.2 addenda included).

## Honest limits

Classical wave superposition toy. Complex amplitudes are a model,
not quantum mechanics. No claim about consciousness, Orch OR, or
coherence in a living brain is made anywhere in this package.

- Orch OR (Penrose & Hameroff, cited only as the theory source)
  is UNPROVEN: no coherence time in a living neuron has ever been
  measured. The deep-research verdict (Dec 2026) is that Orch OR
  is speculative / not supported on current evidence — warm
  coherence is suggestive in vitro only (Babcock et al. 2024
  superradiance; Kalra et al. 2023 exciton migration 6.6 nm),
  the parameter-free Diosi-Penrose model is excluded by XENONnT
  2026 (R0 > 4.5e-10 m, 95% CL, ~90x above the parameter-free
  value), and Penrose's 2020 Nobel was for black-hole formation,
  not Orch OR.
- The microtubule link is a geometric mapping analogy. Honeycomb
  is bee geometry, not tubulin geometry. The seam rule (one extra
  turn factor per crossing) is a designed rule of this toy.
- The geometric phase (pi/3 per turn) and the turn factor (0.8)
  are designed parameters, not measured physical constants. The
  disorder is a 5% per-link jitter averaged over 5 seeds, drawn
  from stdlib random.Random.
- The visibility wrap at turn-count differences 4–5 is a
  property of the toy's periodic phase, not a physical prediction.
- The square lattice (v0.1.1) is a geometry test only, not a
  microtubule claim: no square result is microtubule evidence.
  The square decoherence plateau near 0.64 is what the model
  predicts for a partially-coherent pair under uniform relative
  phase, not a fall to zero.
- The tau sweep (v0.1.2) is a geometry test of the toy: it
  separates the two jobs of a turn (cutting transmission vs
  rotating phase). No tau value is a physical constant of any
  real system, and no tau result is a microtubule claim.
  V_min at tau = 0.95 is a near-cancellation and the least stable
  number in the package (frozen-seed honeycomb 0.0453 vs analytic
  0.0385; square 0.0411 vs analytic 0.0256; second-seed values
  higher still) -- reported, not hidden.
- Brisson sole author. No partner, funding, or endorsement exists.
