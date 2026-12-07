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

- Visibility: **PASS** — gap 0.1203 (frozen-seed gap 0.1233, spread 0.0030); curve 1.000, 0.868, 0.517, 0.203, 0.548, 0.880.
- Decoherence: **PASS** — mean V = 1.000, 0.985, 0.871, 0.724, 0.637 (frozen-seed V(0.5) 0.7238, spread 0.0000 at sigma = 0.5).

## The reading in one sentence

**On a honeycomb, turns do two things at once: each 60-degree
turn cuts transmission by a factor 0.8 and rotates the wave's
phase by 60 degrees, so a zigzag path both arrives weaker and
interferes worse than a straight one — until the phase wraps
past half a cycle and the interference comes back.**

## Run it

```bash
make test    # 47 tests, stdlib unittest
make run     # full claim table, with the second-seed repeat
```

Requires Python ≥ 3.10. Stdlib only — no NumPy, no network.

## Files

- `bee_superposition_microtubule/honeycomb.py` — the hexagonal lattice (cells, neighbours, vertex patch, Hales perimeters) and the paths through it (straight, zigzag, fixed-turn-count).
- `bee_superposition_microtubule/superposition.py` — the per-link transmission law, complex amplitudes, visibility, phase noise, parallel paths.
- `bee_superposition_microtubule/microtubule.py` — the 13-protofilament cylinder mapping: axial and helical paths, dimer advances, seam crossings.
- `bee_superposition_microtubule/lab.py` — the measured claims (1)–(7) and the second-seed repeat.
- `PREREG.md` — the preregistration: claims, bars, pilot seed, directions, written before the final run.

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
- Brisson sole author. No partner, funding, or endorsement exists.
