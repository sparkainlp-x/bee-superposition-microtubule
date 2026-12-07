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

---

# Preregistration addendum — v0.1.1: the square-lattice test

Written BEFORE the v0.1.1 final run. Claims (1)–(7), their bars
and their v0.1.0 results are untouched; the square work is new
claims (8)–(13). Same frozen seeds {42, 7, 1234, 2026, 2718},
same second seeds {43, 8, 1235, 2027, 2719}, same settings
h = 0.5, w = 6, path length 6 steps.

## Model (square)

The square lattice (square.py): 4 neighbours per cell at 90-degree
steps, neighbour distance 1, interior angle 90 degrees,
checkerboard-bipartite. The per-link law is the SAME law as v0.1.0
(T = tau^m * (1 - h)^w * prod(1 + eps_i), tau = 0.8, eps ~
N(0, 0.05)); only the turn count and the geometric phase change.
The phase rule of the toy is "the turn angle itself", so on the
square lattice PHASE_PER_TURN = pi/2 per 90-degree turn (not pi/3
as on the honeycomb). The square lattice is a geometry test only:
it is NOT a microtubule claim and NOT bee geometry, and no square
result below is presented as microtubule evidence.

## Analytic predictions (re-derived from the model, no disorder)

A path with m turns has amplitude magnitude
A(m) = sqrt(0.8^m * 0.5^6) and phase m * pi/2. Superposing a
straight path (m = 0, A = 0.125, phase 0) with an m-turn path,
V = |A(0) + A(m) * exp(i * m * pi/2)| / (A(0) + A(m)):

    dm = 0: A = 0.125000, phase 0    -> V = 1.0000
    dm = 1: A = 0.111803, phase pi/2 -> V = 0.7082
    dm = 2: A = 0.100000, phase pi   -> V = 0.1111 (minimum)
    dm = 3: A = 0.089443, phase 3pi/2 -> V = 0.7168
    dm = 4: A = 0.080000, phase 2pi  -> V = 1.0000 (full return)

So the square minimum is at dm = 2 and the return at dm = 4,
where the honeycomb's minimum is at dm = 3 (phase pi at 3 turns
of pi/3) and its return at dm = 6 (phase 2pi at 6 turns of pi/3;
honeycomb V(dm=3) = 0.1658 by the same arithmetic). If the
measured square minimum/return land at 2/4, the wrap moves with
the lattice angle and is geometry, not a honeycomb artefact; if
they do not, the phase rule itself is wrong.

Decoherence expectation for claim (12) (straight + 1-turn pair,
V(0) = 0.7082): the relative phase noise is delta ~ N(0,
sigma * sqrt(12)) (each path sums 6 links). Integrating
|a1 + a2 * exp(i * (pi/2 + delta))| / (a1 + a2) over that
Gaussian (deterministic quadrature, no random draws) gives
E[V] = 0.7082, 0.6978, 0.6496, 0.6406, 0.6404 for sigma = 0, 0.1,
0.3, 0.5, 1.0. The model therefore predicts V falls from 0.7082
and then PLATEAUS near 0.64 for sigma >= 0.5 (once the relative
phase is uniform, V is the uniform-phase average) -- NOT a fall
to zero. No claim is made that V falls from sigma = 0.5 to 1.0.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0. The pilot was used ONLY to check
directions, on seed 99, for the curve shape, the decoherence
sweep, and the shuffled turn-count ratio. Pilot values on seed 99:
curve dm 0..4 = 1.0000, 0.7113, 0.1634, 0.7236, 1.0000 (falling
0->2, rising 2->4, minimum at 2); decoherence mean V = 0.7082,
0.6969, 0.6444, 0.6343, 0.6149 for sigma = 0, 0.1, 0.3, 0.5, 1.0
(strictly falling on this seed); shuffled ratio = 1.014.

Disclosure: the pilot used seed 99 ONLY. No frozen-seed or
second-seed value was printed or seen before the bars below were
frozen. The analytic decoherence expectations above are
deterministic quadrature, not data. A robustness check on seeds
1..10 (not frozen, not second seeds) showed per-seed strict
falling is unreliable at the 0 -> 0.1 step (4 of 10 seeds rise)
and at the 0.5 -> 1.0 step (expected difference 0.0002, a coin
flip) -- that is WHY claim (12) bars are drop-based and plateau-
aware instead of strictly-monotone across the whole grid. The
bars below were set from the analytic predictions with wide
margins, not tuned to the pilot numbers: the V(2) bar (0.30) is
nearly 3x the analytic value (0.1111); the V(0.5) bar (0.68) is
0.04 above the analytic expectation (0.6406).

## Claims (8)–(13), directions, bars

### (8) Square geometry
Direction: exact, no sweep. Bar: all 7 checks exact -- 4
neighbours, 90-degree steps (angles 0, 90, 180, 270), neighbour
distance 1.0, interior angle 90 degrees, 3x3 checkerboard patch
bipartite with 9 cells split 5 even / 4 odd, square perimeter
4.0000 for unit area, Hales order hexagon 3.7224 < square 4.0000.

### (9) Square turn cost
Direction: log transmission falls linearly as the number of
90-degree turns rises. Bar: |slope - log(0.8)| <= 0.05 and
R^2 >= 0.90, mean over frozen seeds, m = 0..5. Expected slope
log(0.8) = -0.2231 (same law as claim 2).

### (10) Square superposition visibility
Direction: V falls as the turn-count difference grows from 0 to
2 (phase difference 0 to pi), then rises as it grows from 2 to 4
(phase wraps past pi). Bars: V strictly decreasing for dm = 0, 1,
2 and strictly increasing for dm = 2, 3, 4 (frozen-seed means);
V(dm = 2) <= 0.30; V(dm = 2) <= V(dm = 1) - 0.2 and V(dm = 2) <=
V(dm = 3) - 0.2; |V(dm = 4) - 1| <= 1e-6. Hand computation (no
disorder): V(dm = 2) = |0.125 - 0.100| / (0.125 + 0.100) = 0.1111.

### (11) Lattice comparison (the discriminating claim)
Direction: the wrap moves with the lattice angle. Bars:
argmin of the square curve (dm 0..4) = 2; argmin of the honeycomb
curve (dm 0..5, claim 3) = 3; |V_square(dm = 4) - 1| <= 1e-6;
|V_honeycomb(dm = 6) - 1| <= 1e-6, where V_honeycomb(dm = 6) is
measured on 7-step paths (straight + path_with_turns(7, 6)) so
that 6 turns fit. If the square minimum/return are 2/4 while the
honeycomb's are 3/6, the wrap is geometry; anything else is a
failure of the phase rule, recorded as FAIL.

### (12) Square decoherence
Direction: mean V falls from its point estimate as phase-noise
sigma grows, then plateaus (analytic expectation above). Pair:
straight + 1-turn path (V = 0.7082 at sigma = 0). Noise model:
as claim (4) -- each link adds delta ~ N(0, sigma); a path's
phase noise is the sum over its 6 links; the two paths' noises
are independent; 400 draws per frozen seed. Bars: V(sigma = 0.5)
<= 0.68; V(sigma = 0.5) <= V(sigma = 0) - 0.04; V(sigma = 0.3) <
V(sigma = 0); V(sigma = 1.0) inside the plateau band [0.55, 0.72].
Sweep-wiring check: the sweep at sigma = 0 must equal the point
estimate V = 0.7082.

### (13) Square null control (must pass as a null)
Direction: no advantage, no visibility. Bars: (a) scrambled
random phases over 100 equal paths give mean V < 0.15 (200 draws
per frozen seed) -- this half is lattice-independent and
replicates claim (7a) exactly, stated as a replication, not a new
measurement; (b) shuffled square turn counts -- both paths
drawing their turn count from the same uniform distribution over
{0..5} -- give a transmission ratio of means inside [0.8, 1.25]
(pilot seed 99: 1.014).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (claims 10 and 12) on
  seeds {43, 8, 1235, 2027, 2719}: report mean and spread against
  the frozen-seed run.
- One swept row recomputed by hand (V of straight + 2-turn square
  path, no disorder: 0.1111) and compared with the helper output.

## What v0.1.1 does NOT claim

The square lattice is a geometry test, not a microtubule claim.
No square result is microtubule evidence. All v0.1.0 limits still
apply: classical wave toy, no claim about consciousness, Orch OR,
or coherence in a living brain.

## Post-run note (v0.1.1, written after the final run; bars and
results above are NOT changed by it)

- Claim (13b), the shuffled square turn-count ratio, came out
  EXACTLY equal to claim (7b) (1.0086). That is by construction,
  not a coincidence: transmission depends only on turn count, and
  the same seeded draw sequences are used in both claims. It is
  a replication, not an independent measurement -- like the
  random-phase half (13a). The genuinely square-specific
  measurements are (8), (9), (10), (11) and (12).
- The second-seed V(dm = 2) is 0.1494 against the frozen-seed
  0.1093 (spread 0.0401, the largest spread in the package):
  V(2) is a near-cancellation, so per-link disorder moves it
  more than the other curve points. The verdict is unchanged
  (bar <= 0.30), but the number itself is the least stable in
  the package -- reported, not hidden.

---

# Preregistration addendum — v0.1.2: the turn-cost (tau) sweep

Written BEFORE the v0.1.2 final run. Claims (1)–(13), their bars
and their v0.1.0/v0.1.1 results are untouched; the tau-sweep work
is new claims (14)–(18). Same frozen seeds {42, 7, 1234, 2026,
2718}, same second seeds {43, 8, 1235, 2027, 2719}, same settings
h = 0.5, w = 6, path length 6 steps (7 steps only for the
honeycomb return at dm = 6, as in claim 11).

## Model (tau as a parameter)

The per-link law is the SAME law (T = tau^m * (1 - h)^w *
prod(1 + eps_i), eps ~ N(0, 0.05)); tau is now a parameter of the
transmission/amplitude machinery, defaulting to 0.8, so every
v0.1.0/v0.1.1 call is unchanged and must reproduce its old
result exactly (asserted in a test). The sweep is
tau in {0.6, 0.8, 0.95} on BOTH lattices. A turn does two jobs:
it cuts transmission (magnitude, set by tau) and it rotates the
phase (set by the turn angle, pi/3 honeycomb, pi/2 square). The
sweep separates them: the position of the visibility minimum is
set by phase, its depth by tau.

## Analytic predictions (re-derived from the model, no disorder)

A path with m turns has amplitude magnitude
A(m) = tau^(m/2) * sqrt(0.5^6) = 0.125 * tau^(m/2) and phase
m * PHASE_PER_TURN. Superposing a straight path (m = 0) with an
m-turn path, V = |A(0) + A(m) * exp(i * m * PHASE_PER_TURN)| /
(A(0) + A(m)). At the minimum the phase difference is pi, so the
amplitudes oppose exactly and V_min = (1 - r) / (1 + r), where
r = tau^(dm_min/2) is the amplitude ratio at the minimum:

    honeycomb (dm_min = 3, r = tau^1.5):
      tau = 0.60: V_min = (1 - 0.4648) / (1 + 0.4648) = 0.3654
      tau = 0.80: V_min = (1 - 0.7155) / (1 + 0.7155) = 0.1658
      tau = 0.95: V_min = (1 - 0.9259) / (1 + 0.9259) = 0.0385
    square (dm_min = 2, r = tau^1):
      tau = 0.60: V_min = (1 - 0.60) / (1 + 0.60) = 0.2500
      tau = 0.80: V_min = (1 - 0.80) / (1 + 0.80) = 0.1111
      tau = 0.95: V_min = (1 - 0.95) / (1 + 0.95) = 0.0256

Full analytic curves (no disorder):

    honeycomb tau = 0.60, dm 0..5: 1.0000, 0.8684, 0.5449, 0.3654, 0.6451, 0.9108
    honeycomb tau = 0.80, dm 0..5: 1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766
    honeycomb tau = 0.95, dm 0..5: 1.0000, 0.8660, 0.5005, 0.0385, 0.5020, 0.8666
    square tau = 0.60, dm 0..4:    1.0000, 0.7128, 0.2500, 0.7528, 1.0000
    square tau = 0.80, dm 0..4:    1.0000, 0.7082, 0.1111, 0.7168, 1.0000
    square tau = 0.95, dm 0..4:    1.0000, 0.7072, 0.0256, 0.7076, 1.0000

So the minimum is at dm = 3 (honeycomb) and dm = 2 (square) for
EVERY tau, and the return is V = 1 at dm = 6 (honeycomb) and
dm = 4 (square) for EVERY tau (phases back in phase, so V = 1
regardless of magnitudes, even with disorder). The depth moves:
V_min(0.95) < V_min(0.8) < V_min(0.6) on both lattices, with
analytic gaps honeycomb 0.1996 and 0.1274, square 0.1389 and
0.0855. Turn-cost slopes: log T linear in turns with slope =
log(tau): log(0.6) = -0.5108, log(0.8) = -0.2231,
log(0.95) = -0.0513. The slope is exact by construction: the
disorder factor prod(1 + eps_i) is the same for every turn count
(same 6 draws per seed), so it cancels in the fit.

Decoherence expectation for claim (18) (square straight + 1-turn
pair at tau = 0.95, V(0) = 0.7072, amplitudes a1 = 0.125,
a2 = 0.1218): the relative phase noise is delta ~ N(0,
sigma * sqrt(12)). Integrating |a1 + a2 * exp(i * (pi/2 +
delta))| / (a1 + a2) over that Gaussian (deterministic Simpson
quadrature, no random draws) gives E[V] = 0.7072, 0.6966, 0.6466,
0.6371, 0.6369 for sigma = 0, 0.1, 0.3, 0.5, 1.0. The model
therefore predicts V falls from 0.7072 and then PLATEAUS near
0.64 for sigma >= 0.5 -- NOT a fall to zero.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0/v0.1.1. The pilot (a scratch script
in /tmp, re-implementing the law independently of the package)
was used ONLY to check directions, on seed 99, for the tau
curves, the slopes, and the claim (18) decoherence sweep.
Pilot values on seed 99 (single seed, not the frozen-seed mean):

    honeycomb tau = 0.60, dm 0..5: 1.0000, 0.8706, 0.5632, 0.4107, 0.6677, 0.9164
    honeycomb tau = 0.80, dm 0..5: 1.0000, 0.8677, 0.5196, 0.2171, 0.5518, 0.8807
    honeycomb tau = 0.95, dm 0..5: 1.0000, 0.8667, 0.5046, 0.0915, 0.5081, 0.8680
    square tau = 0.60, dm 0..4:    1.0000, 0.7184, 0.2993, 0.7644, 1.0000
    square tau = 0.80, dm 0..4:    1.0000, 0.7113, 0.1634, 0.7236, 1.0000
    square tau = 0.95, dm 0..4:    1.0000, 0.7086, 0.0788, 0.7101, 1.0000

    argmin = 3 (honeycomb) and 2 (square) at every tau, on seed 99.
    V_min gaps on seed 99: honeycomb 0.4107 - 0.2171 = 0.1936 and
    0.2171 - 0.0915 = 0.1256; square 0.2993 - 0.1634 = 0.1359 and
    0.1634 - 0.0788 = 0.0846 -- all in the predicted direction.
    Slopes on seed 99: -0.510826, -0.223144, -0.051293, exact to
    ~1e-16 against log(tau).
    Decoherence Monte Carlo, seed 99, square tau = 0.95 pair:
    mean V = 0.7072, 0.6957, 0.6416, 0.6312, 0.6111 for sigma = 0,
    0.1, 0.3, 0.5, 1.0 (400 draws; V(0.5) = 0.6312, drop from
    V(0) = 0.0760).

Disclosure: the pilot used seed 99 ONLY. No frozen-seed or
second-seed value was printed or seen before the bars below were
frozen. The bars below were set from the analytic predictions
with wide margins, not tuned to the pilot numbers: every V_min
band below is at least ~0.07 wide around its analytic value, and
every ordering-gap bar is at most half the analytic gap. The
single-seed pilot V_min values sit up to ~0.05 above the analytic
values (a near-cancellation is moved by disorder); the bands
below are wide enough to hold them, and the frozen-seed mean
(5 seeds) is expected to sit closer to the analytic value than a
single seed does.

## Claims (14)–(18), directions, bars

### (14) Tau-sweep turn cost
Direction: log transmission falls linearly as the number of
turns rises, with slope = log(tau), for every tau in {0.6, 0.8,
0.95} on BOTH lattices. Bars: for each of the 6 fits (2 lattices
x 3 taus), |slope - log(tau)| <= 0.05 and R^2 >= 0.90, mean over
frozen seeds, m = 0..5. Expected slopes: log(0.6) = -0.5108,
log(0.8) = -0.2231, log(0.95) = -0.0513.

### (15) Tau-sweep honeycomb visibility
Direction: the minimum stays at dm = 3 for every tau (position
set by phase), while its depth falls as tau rises toward 1
(magnitudes equalise, so the opposite-phase cancellation
deepens). Bars: argmin of the dm 0..5 curve = 3 for each tau;
V_min in the bands tau = 0.6: [0.22, 0.50], tau = 0.8: [0.08,
0.28], tau = 0.95: [0.00, 0.15]; ordering V_min(0.6) -
V_min(0.8) >= 0.10 and V_min(0.8) - V_min(0.95) >= 0.05;
return |V(dm = 6) - 1| <= 1e-6 for each tau (measured on 7-step
paths, as in claim 11). Hand computation (no disorder):
V_min(tau = 0.6) = (1 - 0.6^1.5) / (1 + 0.6^1.5) = 0.3654.

### (16) Tau-sweep square visibility
Direction: the minimum stays at dm = 2 for every tau, while its
depth falls as tau rises toward 1. Bars: argmin of the dm 0..4
curve = 2 for each tau; V_min in the bands tau = 0.6: [0.12,
0.40], tau = 0.8: [0.03, 0.22], tau = 0.95: [0.00, 0.12];
ordering V_min(0.6) - V_min(0.8) >= 0.05 and V_min(0.8) -
V_min(0.95) >= 0.03; return |V(dm = 4) - 1| <= 1e-6 for each
tau. Hand computation (no disorder): V_min(tau = 0.95) =
(1 - 0.95) / (1 + 0.95) = 0.0256.

### (17) Separation (position stays, depth moves)
Direction: the two jobs of a turn separate -- position is set by
phase (lattice angle), depth by tau (magnitude). Bars: argmin
honeycomb = 3 and argmin square = 2 at every tau in {0.6, 0.8,
0.95} (6 argmins total), AND the V_min ordering holds on both
lattices (V_min(0.95) < V_min(0.8) < V_min(0.6), with the same
gap bars as claims 15 and 16). This claim COMBINES the numbers
of claims (15) and (16); it is not an independent measurement,
stated as such (like claim 11, which combines the two curves).

### (18) Decoherence spot-check at tau = 0.95 (square)
Direction: mean V of a square straight + 1-turn pair at
tau = 0.95 falls from its point estimate as phase-noise sigma
grows, then plateaus near 0.64 (analytic quadrature above).
Pair: straight + 1-turn, V(0) = 0.7072. Noise model: as claim
(4)/(12) -- each link adds delta ~ N(0, sigma); a path's phase
noise is the sum over its 6 links; the two paths' noises are
independent; 400 draws per frozen seed. Bars (drop-based, as
claim 12 -- NOT strict monotonicity, because the plateau makes
per-step falling unreliable): V(sigma = 0.5) <= 0.68;
V(sigma = 0.5) <= V(sigma = 0) - 0.03; V(sigma = 0.3) <
V(sigma = 0); V(sigma = 1.0) inside the plateau band [0.55,
0.72]. Sweep-wiring check: the sweep at sigma = 0 must equal the
point estimate V = 0.7072. NOTE: a honeycomb straight + straight
pair was NOT chosen for this spot-check, because both its paths
have m = 0, so tau does not enter it at all -- it would merely
replicate claim (4). The square 1-turn pair is the tau-sensitive
choice.

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (tau curves on both
  lattices, claims 15 and 16, and the claim 18 decoherence spot
  check) on seeds {43, 8, 1235, 2027, 2719}: report mean and
  spread against the frozen-seed run, especially for the
  near-cancellation V_min values (square tau = 0.95 and honeycomb
  tau = 0.95).
- One swept row recomputed by hand (V of straight + 2-turn square
  path at tau = 0.95, no disorder: 0.0256) and compared with the
  helper output.
- Baseline check: the tau machinery at tau = 0.8 must reproduce
  the v0.1.0/v0.1.1 numbers exactly (claims 2, 3, 9, 10, 11
  unchanged in the final run).

## What v0.1.2 does NOT claim

The tau sweep is a geometry test of the toy: it separates the
two jobs of a turn (cutting transmission vs rotating phase).
No tau result is a microtubule claim, and no tau value is a
physical constant of any real system. All v0.1.0/v0.1.1 limits
still apply: classical wave toy, no claim about consciousness,
Orch OR, or coherence in a living brain.
