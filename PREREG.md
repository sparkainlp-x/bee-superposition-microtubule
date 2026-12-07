# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
# Preregistration — Bee Superposition on a Microtubule Map, v0.1.0

Written BEFORE the final run. Bars are frozen here and in `lab.py`;
they must not move after the final result is seen. A claim that
fails is recorded as FAIL, honestly.

## Model (fixed)

Classical wave toy, stdlib only. A path contributes a complex
amplitude A = sqrt(T) * exp(i * phi), phi = m * pi/3, where m is
the path's turn count (geometric turns plus seam crossings).
Transmission reuses the bee-geometry-tunneling v0.1.0 per-link law
exactly: T = tau^m * (1 - h)^w * prod(1 + eps_i), tau = 0.8 per
60-degree turn, eps ~ N(0, 0.05) per link, drawn from stdlib
random.Random. Visibility V = |sum(A)| / sum(|A|), defined once,
used everywhere. Fixed settings for the measured claims: barrier
height h = 0.5, barrier width w = 6 links, path length 6 steps.
Frozen seeds: {42, 7, 1234, 2026, 2718}. Second-seed repeat:
{43, 8, 1235, 2027, 2719}.

## Pilot

Pilot seed: 99. The pilot was used ONLY to check directions, on
seed 99, for the decoherence sweep, the random-phase null, and the
shuffled turn-count ratio. Pilot values on seed 99: decoherence
mean V = 1.000, 0.986, 0.878, 0.721, 0.649 for sigma = 0, 0.1, 0.3,
0.5, 1.0; random-phase mean V = 0.093 (max single draw 0.217);
shuffled ratio of means = 1.014.

Disclosure: the pilot script also printed the V curve and the
axial/helical ratio on the frozen seeds while checking directions.
That was a pilot-hygiene slip, recorded here rather than hidden.
The bars below were set from the analytic predictions, with wide
margins, not tuned to those numbers: the visibility gap bar (0.05)
is less than half the analytic gap (1 - 0.8766 = 0.1234, from the
hand computation in the tests), and the ratio bar (2) is well
below the analytic ratio (0.8^-5 = 3.05). The second-seed repeat
of claims (3) and (4) is an independent check on fresh seeds.

## Claims, directions, bars

### (1) Geometry
Direction: exact, no sweep. Bar: all 8 checks exact — 6 neighbours,
60-degree steps, neighbour distance sqrt(3), interior angle 120
degrees, 7-cell vertex patch bipartite with 24 vertices / 30 edges /
12 per sublattice, Hales order hex 3.7224 < square 4.0000 <
triangle 4.5590 for unit area.

### (2) Turn cost
Direction: log transmission falls linearly as the number of
60-degree turns rises. Bar: |slope - log(0.8)| <= 0.05 and
R^2 >= 0.90, mean over frozen seeds. Expected slope log(0.8) =
-0.2231. Pilot (no disorder): slope -0.223144, exact.

### (3) Superposition visibility
Direction: V(straight + straight) > V(straight + zigzag); V falls
as the turn-count difference grows, over differences 0..3 turns
(phase difference 0 to pi). Bars: gap V(s+s) - V(s+z) >= 0.05;
V strictly decreasing for turn-count differences 0, 1, 2, 3.
The full curve to difference 5 is reported but NOT claimed
monotonic: the phase wraps past pi, so V is expected to rise again
at differences 4 and 5. Hand computation (no disorder): V(s+z) =
0.8766, gap = 0.1234.

### (4) Decoherence
Direction: mean V falls as phase-noise sigma grows. Noise model:
each link of a path adds delta ~ N(0, sigma) radians; a path's
phase noise is the sum over its 6 links; the two paths' noises
are independent; 400 draws per frozen seed; pair is straight +
straight (V = 1 at sigma = 0). Sigma grid: 0, 0.1, 0.3, 0.5, 1.0.
Bars: mean V strictly decreasing across the grid; V(sigma = 0.5)
<= 0.85. Pilot seed 99: V(0.5) = 0.721, distance to bar 0.129.
Sweep-wiring check: the sweep helper at sigma = 0 must equal the
point estimate V = 1.0.

### (5) Microtubule mapping
Direction: axial transmission > helical transmission; helical
visibility < axial visibility. Bars: ratio T_axial / T_helical
>= 2; gap V_axial - V_helical >= 0.05, where V_axial is the
axial + axial superposition and V_helical is the axial + helical
superposition (the two routes available on the cylinder).
Analytic expectation: ratio = 0.8^-5 = 3.05 (5 turns difference).
NOTE: the visibility half of this claim is claim (3) restated
under the mapping, not an independent measurement. Mapping facts:
13 protofilaments, dimer spacing 8 nm, one seam; 6-step axial
path advances 48 nm, 6-step helical path advances 24 nm and wraps
3/13 of the cylinder, crossing the seam 0 times; a full wrap takes
26 steps, advances 104 nm, crosses the seam once.

### (6) Parallel paths
Direction: total transmitted amplitude grows with the number N of
parallel in-phase honeycomb paths; V stays <= 1. Bars: total
amplitude strictly increasing for N = 1, 2, 3, 4, 6, 12; V <= 1
+ 1e-12 for every N; coherent intensity / incoherent intensity
= N within 1e-9. (Designed identity, stated as such: identical
in-phase amplitudes add coherently.)

### (7) Null control (must pass as a null)
Direction: no advantage, no visibility. Bars: (a) scrambled
random phases over 100 equal paths give mean V < 0.15 (200 draws
per frozen seed; pilot seed 99 mean V = 0.093, distance to bar
0.057); (b) shuffled turn counts -- both paths drawing their turn
count from the same uniform distribution over {0..5} -- give a
transmission ratio of means inside [0.8, 1.25] (pilot seed 99:
1.014, distance to nearest bar 0.186).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (claims 3 and 4) on
  seeds {43, 8, 1235, 2027, 2719}: report mean and spread against
  the frozen-seed run.
- One swept row recomputed by hand (V of straight + zigzag, no
  disorder: 0.8766) and compared with the helper output.

## What this package does NOT claim

Classical wave superposition toy. Complex amplitudes are a model,
not quantum mechanics. No claim about consciousness, Orch OR, or
coherence in a living brain. Orch OR (Penrose & Hameroff) is
UNPROVEN: no coherence time in a living neuron has ever been
measured; warm coherence is suggestive in vitro only (Babcock 2024
superradiance, Kalra 2023 exciton migration 6.6 nm); the
parameter-free Diosi-Penrose model is excluded by XENONnT 2026;
Penrose's 2020 Nobel was for black-hole formation, not Orch OR.
The microtubule link is a geometric mapping analogy; honeycomb is
bee geometry, not tubulin geometry.
