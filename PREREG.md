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

---

# Preregistration addendum — v0.1.3: the barrier-height (h) sweep

Written BEFORE the v0.1.3 final run. Claims (1)–(18), their bars
and their v0.1.0/v0.1.1/v0.1.2 results are untouched; the h-sweep
work is new claims (19)–(22). Same frozen seeds {42, 7, 1234,
2026, 2718}, same second seeds {43, 8, 1235, 2027, 2719}, same
settings tau = 0.8, w = 6, path length 6 steps (7 steps only for
the honeycomb return at dm = 6, as in claim 11). The sweep is
h in {0.0, 0.25, 0.5, 0.75} on BOTH lattices.

## Model (h as a parameter)

The per-link law is the SAME law (T = tau^m * (1 - h)^w *
prod(1 + eps_i), eps ~ N(0, 0.05), tau = 0.8); h is now swept
instead of held at 0.5. The span {0.0, 0.25, 0.5, 0.75} is the
informative range: h = 0 is the no-op barrier (T = tau^m *
prod(1 + eps_i)); h = 0.75 already cuts the straight-path
transmission by (0.25)^6 = 1/4096; h = 1 is EXCLUDED because it
is degenerate (T = 0 on every link, both amplitudes zero, V = 0
by the all-zero rule of `visibility`) -- it would test the
clamp, not the interference. h = 0.5 is included, so the sweep
reproduces the v0.1.0/v0.1.1/v0.1.2 numbers exactly at that row
(asserted in a test).

## Analytic predictions (re-derived from the model, no disorder)

The key question, worked out from the code BEFORE measuring:
is V_min h-invariant because the (1 - h)^w factor is common to
both interfering paths and cancels in the visibility ratio?

YES, exactly, by inspection of `superposition.transmission` and
`superposition.superpose`. Both paths of a pair (straight m = 0
and m-turn) run through the SAME barrier block: `barrier_links`
is a centred block of w = 6 links on a 6-step path on either
lattice, so w is identical for both paths. Each amplitude is

    A = sqrt(tau^m * (1 - h)^6 * prod(1 + eps_i)) * exp(i * phi),

so the factor sqrt((1 - h)^6) = (1 - h)^3 multiplies BOTH
amplitudes identically and cancels exactly in
V = |sum(A)| / sum(|A|). The disorder draws do not break the
cancellation either: the draws come from the same `Random(s)`
sequence per seed regardless of h, so the magnitude-ratio
perturbation sqrt(Pm / P0) is h-independent too. The ONLY
h-dependence anywhere in the visibility path is the clamp
T in [0, 1]: at h = 0, T(straight) = prod(1 + eps_i) (mean 1,
sd ~ sqrt(6) * 0.05 = 0.122) exceeds 1 on roughly half the
draws, so clamping pulls the straight-path amplitude down a
little and can shift V_min by ~0.01 at h = 0 only. At h >= 0.25
the largest possible T is 0.75^6 * prod ~ 0.25, far below 1,
so the clamp never binds. The bars below are wide enough to
hold a ~0.01 clamp shift at h = 0.

Therefore, analytically (no disorder, tau = 0.8), the visibility
curve is the SAME at every h -- the tau = 0.8 rows of the v0.1.2
addendum, unchanged:

    honeycomb dm 0..5: 1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766
    square dm 0..4:    1.0000, 0.7082, 0.1111, 0.7168, 1.0000

V_min honeycomb = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658 at
dm = 3; V_min square = (1 - 0.8) / (1 + 0.8) = 0.1111 at dm = 2;
returns V = 1 at dm = 6 (honeycomb) and dm = 4 (square) -- phases
back in phase, so V = 1 regardless of magnitudes, even with
disorder, at every h.

Absolute transmission, by contrast, DOES fall with h: the
straight path has T = (1 - h)^6 * prod(1 + eps_i), so

    T(h) / T(0) = (1 - h)^6 exactly per seed (same draws),
    h = 0.25: 0.75^6 = 0.17798
    h = 0.50: 0.50^6 = 0.015625
    h = 0.75: 0.25^6 = 0.00024414

up to the h = 0 clamp: T(0) is min(prod, 1), so the measured
ratio is (1 - h)^6 * prod / min(prod, 1) >= (1 - h)^6, lifted
by ~5% on the mean (E[min(prod, 1)] ~ 0.95 for prod ~ N(1,
0.122^2)). The ratio bar below ([0.85, 1.20] relative) holds
that lift with margin.

The turn-cost slope is also h-invariant: log T(m) = m * log(tau)
+ 6 * log(1 - h) + sum log(1 + eps_i), so (1 - h)^6 moves the
intercept only; the slope stays log(0.8) = -0.2231 at every h.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0/v0.1.1/v0.1.2. The pilot (a scratch
script in /tmp, re-implementing the law independently of the
package) was used ONLY to check directions, on seed 99, for the
h curves and the transmission ratios. Pilot values on seed 99
(single seed, not the frozen-seed mean):

    honeycomb curves dm 0..5:
      h = 0.00: 1.0000, 0.8677, 0.5194, 0.2161, 0.5515, 0.8806
      h = 0.25: 1.0000, 0.8677, 0.5196, 0.2171, 0.5518, 0.8807
      h = 0.50: 1.0000, 0.8677, 0.5196, 0.2171, 0.5518, 0.8807
      h = 0.75: 1.0000, 0.8677, 0.5196, 0.2171, 0.5518, 0.8807
    square curves dm 0..4:
      h = 0.00: 1.0000, 0.7112, 0.1624, 0.7234, 1.0000
      h = 0.25: 1.0000, 0.7113, 0.1634, 0.7236, 1.0000
      h = 0.50: 1.0000, 0.7113, 0.1634, 0.7236, 1.0000
      h = 0.75: 1.0000, 0.7113, 0.1634, 0.7236, 1.0000

    argmin = 3 (honeycomb) and 2 (square) at every h, on seed 99.
    The h = 0.25 / 0.50 / 0.75 curves are IDENTICAL to each other
    (the (1 - h)^w factor cancels exactly, as predicted); h = 0
    differs only in the 4th decimal (the clamp, ~0.001 on V_min
    here, smaller than the ~0.01 rough estimate -- the estimate
    was conservative). V_min sits above the analytic value on
    this single seed (0.2171 vs 0.1658 honeycomb, 0.1634 vs
    0.1111 square): a near-cancellation is lifted by disorder,
    as in v0.1.2; the frozen-seed mean (5 seeds) is expected to
    sit closer to the analytic value than a single seed does.
    T ratios on seed 99: 0.178738 / 0.015692 / 0.000245 vs
    analytic 0.177979 / 0.015625 / 0.000244 (relative 1.0043
    each -- the h = 0 clamp binds on this seed, T(0) = 1.000000
    after clamping, lifting every ratio by 0.4%).

Disclosure: the pilot used seed 99 ONLY. No frozen-seed or
second-seed value was printed or seen before the bars below
were frozen. The bars below were set from the analytic
predictions with wide margins, not tuned to the pilot numbers:
the V_min bands are the SAME bands as the v0.1.2 tau = 0.8
bands ([0.08, 0.28] honeycomb, [0.03, 0.22] square); the
spread bar (0.10) is ~10x the pilot's observed spread
(0.0010 honeycomb, 0.0010 square); the ratio band [0.85, 1.20]
is ~50x the pilot's 0.4% clamp lift.

## Claims (19)–(22), directions, bars

### (19) h-sweep honeycomb visibility
Direction: the minimum stays at dm = 3 for every h (position
set by phase, not by barrier height), and its depth does NOT
move with h -- V_min is h-invariant, because (1 - h)^w is
common to both paths and cancels in the visibility ratio.
Bars: argmin of the dm 0..5 curve = 3 for each h in {0.0,
0.25, 0.5, 0.75}; V_min in the band [0.08, 0.28] for each h
(analytic 0.1658); h-invariance: max_h V_min - min_h V_min
<= 0.10; return |V(dm = 6) - 1| <= 1e-6 for each h (measured
on 7-step paths, as in claim 11). Hand computation (no
disorder): V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658,
the same at every h.

### (20) h-sweep square visibility
Direction: the minimum stays at dm = 2 for every h, and its
depth does NOT move with h. Bars: argmin of the dm 0..4 curve
= 2 for each h; V_min in the band [0.03, 0.22] for each h
(analytic 0.1111); h-invariance: max_h V_min - min_h V_min
<= 0.10; return |V(dm = 4) - 1| <= 1e-6 for each h. Hand
computation (no disorder): V_min = (1 - 0.8) / (1 + 0.8) =
0.1111, the same at every h.

### (21) h-sweep transmission scaling
Direction: absolute transmission falls as (1 - h)^6 while the
turn-cost slope stays log(0.8) -- the barrier cuts the
magnitude, not the geometry. Bars: mean straight-path
transmission over frozen seeds, honeycomb: for h in {0.25,
0.5, 0.75}, the measured ratio T(h) / T(0) is within
[0.85, 1.20] times the analytic (1 - h)^6 (0.17798 /
0.015625 / 0.00024414); turn-cost slope: for each h in {0.0,
0.25, 0.5, 0.75}, |slope - log(0.8)| <= 0.05 and R^2 >= 0.90,
mean over frozen seeds, m = 0..5 (honeycomb; the square fits
use the same draws and the same law, so they replicate the
honeycomb fits exactly -- reported as a replication, not an
independent measurement). Hand computation (no disorder):
T(straight, h) = (1 - h)^6.

### (22) Separation (position and depth stay put while transmission falls)
Direction: the barrier height separates cleanly from the
interference: position (argmin) and depth (V_min) are
h-invariant on both lattices, while absolute transmission
falls by (1 - h)^6. Bars: argmin honeycomb = 3 and argmin
square = 2 at every h in {0.0, 0.25, 0.5, 0.75} (8 argmins
total), AND the V_min spread across h <= 0.10 on both
lattices, AND the transmission ratios inside [0.85, 1.20] x
analytic (same bars as claims 19, 20, 21). This claim
COMBINES the numbers of claims (19), (20) and (21); it is
not an independent measurement, stated as such (like claim
17, which combines claims 15 and 16).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (h curves on both
  lattices, claims 19 and 20, and the claim 21 transmission
  ratios) on seeds {43, 8, 1235, 2027, 2719}: report mean and
  spread against the frozen-seed run, especially for the
  near-cancellation V_min values.
- One swept row recomputed by hand (V of straight + 3-turn
  honeycomb path at h = 0.25, no disorder: 0.1658) and compared
  with the helper output.
- Baseline check: the h machinery at h = 0.5 must reproduce
  the v0.1.0/v0.1.1/v0.1.2 numbers exactly (claims 2, 3, 9, 10,
  11, 15, 16 unchanged in the final run).

## What v0.1.3 does NOT claim

The h sweep is a geometry test of the toy: it separates the
barrier height (absolute transmission) from the interference
(position and depth of the visibility minimum). No h result is
a microtubule claim, and no h value is a physical constant of
any real system. All v0.1.0/v0.1.1/v0.1.2 limits still apply:
classical wave toy, no claim about consciousness, Orch OR, or
coherence in a living brain.

# Preregistration addendum — v0.1.4: the barrier-width (w) sweep

Written BEFORE the v0.1.4 final run. Claims (1)–(22), their bars
and their v0.1.0/v0.1.1/v0.1.2/v0.1.3 results are untouched; the
w-sweep work is new claims (23)–(26). Same frozen seeds {42, 7,
1234, 2026, 2718}, same second seeds {43, 8, 1235, 2027, 2719},
same settings tau = 0.8, h = 0.5. The sweep is w in {0, 2, 4, 6,
8} on BOTH lattices.

## Model (w as a parameter) and the 8-step design decision

The per-link law is the SAME law (T = tau^m * (1 - h)^w *
prod(1 + eps_i), eps ~ N(0, 0.05), tau = 0.8, h = 0.5); w is now
swept instead of held at 6. The span {0, 2, 4, 6, 8} is the
informative range: w = 0 is the informative edge (no barrier
links at all, T = tau^m exactly, no disorder draws, so the
visibility curve is the analytic curve exactly); w = 8 already
cuts the straight-path transmission by 0.5^8 = 1/256.

Design decision, forced by the code and stated here before the
run: `barrier_links` returns a centred block of min(w, n) links,
where n is the path's edge count. On a 6-step path w = 8 would
be IDENTICAL to w = 6 (clamped), and on a 7-step path (the
existing return treatment of claim 11) w = 8 would clamp to 7
-- so neither the 6-step nor the 7-step paths can carry the
w = 8 row. The whole w sweep therefore runs on 8-STEP paths
(STEPS_W = 8) on both lattices, so every w in {0, 2, 4, 6, 8}
is a real block of exactly w barrier links, and the honeycomb
return at dm = 6 fits on the same paths (6 turns <= 7 max on
8 steps; no separate 7-step treatment is needed). Path length
is NOT a parameter of the law -- transmission depends on m, w
and the draws only, phase on m only -- so the w = 6 row on
8-step paths reproduces the 6-step w = 6 numbers exactly; the
pilot verifies this (max abs diff 0.0 on both lattices, seed
99), and a test asserts it on the frozen seeds.

## Analytic predictions (re-derived from the model, no disorder)

The key question, worked out from the code BEFORE measuring:
is V_min w-invariant in the no-disorder limit, as it was
h-invariant -- and does the growing disorder count with w move
it in practice? The h sweep could not test this: its disorder
count was fixed at 6 links whatever h was.

YES to w-invariance in the no-disorder limit, exactly, by the
same inspection as the h sweep. Both paths of a pair run
through the SAME barrier block (a centred block of w links on
an 8-step path on either lattice), so each amplitude is

    A = sqrt(tau^m * (1 - h)^w * prod(1 + eps_i)) * exp(i * phi),

and the factor sqrt((1 - h)^w) = 0.5^(w/2) multiplies BOTH
amplitudes identically and cancels exactly in
V = |sum(A)| / sum(|A|). Therefore, analytically (no disorder,
tau = 0.8, h = 0.5), the visibility curve is the SAME at every
w -- the tau = 0.8 rows of the v0.1.2 addendum, unchanged:

    honeycomb dm 0..5: 1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766
    square dm 0..4:    1.0000, 0.7082, 0.1111, 0.7168, 1.0000

V_min honeycomb = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658 at
dm = 3; V_min square = (1 - 0.8) / (1 + 0.8) = 0.1111 at dm = 2;
returns V = 1 at dm = 6 (honeycomb) and dm = 4 (square) -- phases
back in phase, so V = 1 regardless of magnitudes, even with
disorder, at every w.

With disorder, V_min DOES move with w, and the scale is
computable before measuring. At the minimum the phase
difference is exactly pi, so per seed V = |1 - r| / (1 + r)
with r = tau^(dm/2) * sqrt(Pm / P0), where Pm and P0 are
products of w factors (1 + eps) each, on disjoint draw sets
(the shared rng serves the straight path first, then the
m-turn path). Var(log r) = 0.25 * 2w * Var(log(1 + eps))
= 0.00125 * w, so sd(log r) = 0.0354 * sqrt(w). With
|dV/d log r| = 0.486 (honeycomb, r0 = 0.7155) and 0.494
(square, r0 = 0.8), sd(V) per seed is 0.0172 * sqrt(w)
(honeycomb) and 0.0175 * sqrt(w) (square): 0.049 per seed at
w = 8, 0 at w = 0 (no draws at all). The frozen-seed MEAN over
5 seeds therefore has sd at most 0.022 at w = 8, and the
Jensen bias is negligible (E[V] shifts by ~0.0004 at w = 8).
The V_min bands below are the SAME bands as the h sweep
([0.08, 0.28] honeycomb, [0.03, 0.22] square): at w = 8 they
sit ~3.9 sigma (honeycomb lower edge) and ~3.7 sigma (square
lower edge) from the analytic values. The spread bar (0.10,
same as the h sweep) is ~4.5x the analytic sd of the noisiest
single row mean (0.022) and ~2x the expected max-min spread
of the five row means (~0.05): wide enough to hold the
disorder growth, tight enough to catch a real w-dependence
(which would show as a systematic drift, not sampling noise).

Absolute transmission, by contrast, DOES fall with w: the
straight path has T = 0.5^w * prod(1 + eps_i), so

    T(w) / T(0) = 0.5^w exactly per seed (same draws),
    w = 2: 0.25
    w = 4: 0.0625
    w = 6: 0.015625
    w = 8: 0.00390625

and T(0) = 1 exactly (w = 0 draws nothing, tau^0 = 1, no
clamp). The measured ratio is the 5-seed mean of prod, whose
relative sd is 0.05 * sqrt(w) / sqrt(5) = 0.063 at w = 8.
The ratio bar below ([0.80, 1.25] relative to analytic) is
-3.2 sigma / +4.0 sigma at w = 8. It is wider than the h
sweep's [0.85, 1.20] for a stated reason: the h ratio had a
known one-sided +6% clamp lift, while the w ratio is centred
at 1.0 with symmetric sampling noise that grows with w, and
no clamp binds anywhere at h = 0.5 (max T is 0.25 * prod at
w = 2, far below 1).

The turn-cost slope is also w-invariant, and exactly so: log
T(m) = m * log(tau) + w * log(1 - h) + sum log(1 + eps_i),
and the claim machinery re-seeds Random(s) per (m, seed), so
the disorder sum is identical across m and the slope is
log(0.8) = -0.2231 with R^2 = 1.0000 at every w. The slope
rows therefore verify the width plumbing (w moves the
intercept only), not a new physical effect -- stated as such.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0/v0.1.1/v0.1.2/v0.1.3. The pilot
(a scratch script in /tmp, re-implementing the law
independently of the package) was used ONLY to check
directions, on seed 99, for the w curves, the transmission
ratios and the turn-cost slopes, all on 8-step paths. Pilot
values on seed 99 (single seed, not the frozen-seed mean):

    honeycomb curves dm 0..5:
      w = 0: 1.0000, 0.8665, 0.5092, 0.1658, 0.5349, 0.8766
      w = 2: 1.0000, 0.8663, 0.5069, 0.1515, 0.5307, 0.8756
      w = 4: 1.0000, 0.8669, 0.5129, 0.1865, 0.5414, 0.8782
      w = 6: 1.0000, 0.8677, 0.5196, 0.2171, 0.5518, 0.8807
      w = 8: 1.0000, 0.8679, 0.5210, 0.2226, 0.5538, 0.8812
    square curves dm 0..4:
      w = 0: 1.0000, 0.7082, 0.1111, 0.7168, 1.0000
      w = 2: 1.0000, 0.7077, 0.0966, 0.7152, 1.0000
      w = 4: 1.0000, 0.7092, 0.1321, 0.7193, 1.0000
      w = 6: 1.0000, 0.7113, 0.1634, 0.7236, 1.0000
      w = 8: 1.0000, 0.7117, 0.1689, 0.7244, 1.0000

    argmin = 3 (honeycomb) and 2 (square) at every w, on seed 99.
    V_min honeycomb 0.1658 / 0.1515 / 0.1865 / 0.2171 / 0.2226
    (single-seed spread 0.0711); V_min square 0.1111 / 0.0966 /
    0.1321 / 0.1634 / 0.1689 (single-seed spread 0.0723). The
    single-seed spread is ~0.07, as the analytic sd predicts
    (per-seed sd ~0.05 at w = 8); the frozen-seed MEAN spread
    is expected near ~0.05, well inside the 0.10 bar. The w = 6
    pilot values (0.2171 honeycomb, 0.1634 square) are the same
    seed-99 values the v0.1.3 pilot reported at h = 0.5, as
    they must be: w = 6, h = 0.5 is the same configuration.
    T ratios on seed 99: relative 0.9909 / 1.0414 / 1.0043 /
    0.9959 for w = 2 / 4 / 6 / 8. Turn-cost slopes on seed 99:
    -0.2231, R^2 = 1.0000 at every w, both lattices implied
    (the fits re-seed per m).

    Design check (seed 99): the hand-computed 8-step w = 6
    curve equals the package's 6-step w = 6 curve EXACTLY on
    both lattices (max abs diff 0.0) -- the 8-step design
    reproduces the v0.1.3 row, as the law requires.

Disclosure: the pilot used seed 99 ONLY. No frozen-seed or
second-seed value was printed or seen before the bars below
were frozen. The bars below were set from the analytic
predictions with the margins derived above, not tuned to the
pilot numbers: the V_min bands are the SAME bands as the h
sweep; the spread bar (0.10) is ~1.4x the pilot's single-seed
spread (0.071) and ~2x the expected mean spread (~0.05);
the ratio band [0.80, 1.25] is ~3x the pilot's largest
relative deviation (1.0414).

## Claims (23)–(26), directions, bars

### (23) w-sweep honeycomb visibility
Direction: the minimum stays at dm = 3 for every w (position
set by phase, not by barrier width), and its depth moves only
by disorder growth, not by a systematic w-dependence -- V_min
is w-invariant in the no-disorder limit, and the frozen-seed
mean spread across w stays inside the bar derived above.
Bars: argmin of the dm 0..5 curve = 3 for each w in {0, 2, 4,
6, 8} (8-step paths); V_min in the band [0.08, 0.28] for each
w (analytic 0.1658); w-invariance: max_w V_min - min_w V_min
<= 0.10; return |V(dm = 6) - 1| <= 1e-6 for each w (measured
on the same 8-step paths). Hand computation (no disorder):
V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658, the same at
every w; at w = 0 the curve is the analytic curve exactly.

### (24) w-sweep square visibility
Direction: the minimum stays at dm = 2 for every w, and its
depth moves only by disorder growth. Bars: argmin of the
dm 0..4 curve = 2 for each w; V_min in the band [0.03, 0.22]
for each w (analytic 0.1111); max_w V_min - min_w V_min
<= 0.10; return |V(dm = 4) - 1| <= 1e-6 for each w. Hand
computation (no disorder): V_min = (1 - 0.8) / (1 + 0.8) =
0.1111, the same at every w.

### (25) w-sweep transmission scaling
Direction: absolute transmission falls as 0.5^w while the
turn-cost slope stays log(0.8) -- the barrier width cuts the
magnitude, not the geometry. Bars: mean straight-path
transmission over frozen seeds, honeycomb, on 8-step paths:
for w in {2, 4, 6, 8}, the measured ratio T(w) / T(0) is
within [0.80, 1.25] times the analytic 0.5^w (0.25 / 0.0625 /
0.015625 / 0.00390625), where T(0) = 1 exactly; turn-cost
slope: for each w in {0, 2, 4, 6, 8}, |slope - log(0.8)| <=
0.05 and R^2 >= 0.90, mean over frozen seeds, m = 0..5
(honeycomb; the square fits use the same draws and the same
law, so they replicate the honeycomb fits exactly -- reported
as a replication, not an independent measurement). Hand
computation (no disorder): T(straight, w) = 0.5^w.

### (26) Separation (position and depth stay put while transmission falls)
Direction: the barrier width separates cleanly from the
interference: position (argmin) and depth (V_min) show no
systematic w-dependence on either lattice, while absolute
transmission falls by 0.5^w. Bars: argmin honeycomb = 3 and
argmin square = 2 at every w in {0, 2, 4, 6, 8} (10 argmins
total), AND the V_min spread across w <= 0.10 on both
lattices, AND the transmission ratios inside [0.80, 1.25] x
analytic (same bars as claims 23, 24, 25). This claim
COMBINES the numbers of claims (23), (24) and (25); it is
not an independent measurement, stated as such (like claim
22, which combines claims 19, 20 and 21).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (w curves on both
  lattices, claims 23 and 24, and the claim 25 transmission
  ratios) on seeds {43, 8, 1235, 2027, 2719}: report mean and
  spread against the frozen-seed run, especially for the
  near-cancellation V_min values.
- One swept row recomputed by hand (V of straight + 3-turn
  honeycomb path at w = 4, no disorder: 0.1658) and compared
  with the helper output.
- Baseline check: the w machinery at w = 6 on 8-step paths
  must reproduce the v0.1.0/v0.1.1/v0.1.2/v0.1.3 numbers
  exactly (claims 2, 3, 9, 10, 11, 15, 16, 19, 20 unchanged
  in the final run; the w = 6 curve equals the 6-step w = 6
  curve exactly).

## What v0.1.4 does NOT claim

The w sweep is a geometry test of the toy: it separates the
barrier width (absolute transmission, falling as 0.5^w, and
the disorder count per path) from the interference (position
and depth of the visibility minimum, with no systematic
w-dependence). No w result is a microtubule claim, and no w
value is a physical constant of any real system. All
v0.1.0/v0.1.1/v0.1.2/v0.1.3 limits still apply: classical
wave toy, no claim about consciousness, Orch OR, or coherence
in a living brain.

---

# Preregistration addendum — v0.1.5: the disorder-strength (sigma) sweep

Written BEFORE the v0.1.5 final run. Claims (1)–(26), their bars
and their v0.1.0/v0.1.1/v0.1.2/v0.1.3/v0.1.4 results are
untouched; the sigma-sweep work is new claims (27)–(31). Same
frozen seeds {42, 7, 1234, 2026, 2718}, same second seeds {43, 8,
1235, 2027, 2719}, same settings tau = 0.8, h = 0.5, w = 8, on
8-step paths (the w sweep's paths, so every w = 8 link is a real
barrier link). The sweep is sigma in {0.025, 0.05, 0.1, 0.2} on
BOTH lattices, where sigma is the per-link disorder strength:
eps ~ N(0, sigma) per barrier link, replacing the fixed
DISORDER_SIGMA = 0.05 of v0.1.0–v0.1.4 (the new parameter
defaults to 0.05, so every earlier call reproduces its old
result exactly, and the sigma = 0.05 row reproduces the v0.1.4
w = 8 row exactly -- asserted in a test).

## Model (sigma as a parameter) and the analytic predictions

The per-link law is the SAME law (T = tau^m * (1 - h)^w *
prod(1 + eps_i), eps ~ N(0, sigma)); sigma is now swept
instead of held at 0.05. The span {0.025, 0.05, 0.1, 0.2} is
the informative range: sigma = 0.025 is half the package's
standing disorder; sigma = 0.2 is four times it, where the
per-seed spread of the near-cancellation V_min is large
enough to measure the scaling cleanly and the fold across
the cancellation becomes visible.

The w sweep showed disorder growth exists (frozen-seed V_min
spread 0.010 across w; second-seed spread 0.057, V_min rising
with w) but could not isolate its sigma-dependence: its
disorder strength was fixed at 0.05. This sweep isolates it:
at fixed w = 8 the only thing that changes with sigma is the
width of the disorder distribution, so any growth of the
V_min spread across seeds with sigma is the sigma-dependence
itself -- the test of whether the frozen-vs-second-seed
contrast was luck or law.

Analytic derivation, worked out from the code BEFORE
measuring. At the minimum the phase difference is exactly pi,
so per seed V = |1 - r| / (1 + r) with r = tau^(dm/2) *
sqrt(Pm / P0), where Pm and P0 are products of w factors
(1 + eps) each. Writing x = log r, V(x) = |tanh(x / 2)|, and
x ~ N(x0, s^2) with x0 = log(tau^(dm/2)) (honeycomb -0.3347,
square -0.2231) and s = sigma * sqrt(w / 2) (at w = 8,
s = 2 * sigma). In the small-s limit sd(V) per seed is
|dV/dx| * s = 0.486 * 2 * sigma = 0.972 * sigma (honeycomb)
and 0.494 * 2 * sigma = 0.988 * sigma (square) -- i.e.
sd(V) ~ sigma * sqrt(w) with coefficient 0.3437 (honeycomb)
and 0.3493 (square), the w-sweep's 0.0172 * sqrt(w) at
sigma = 0.05 restated. But the linear limit BREAKS at large
s: as the mass of x crosses the fold at x = 0, V stops
falling with |x| and rises again, so sd(V) saturates and
E[V] lifts. The honest predictions therefore come from
deterministic Simpson quadrature over x ~ N(x0, s^2) of
V(x) = |tanh(x / 2)| (no random draws), computed in the
pilot:

    honeycomb E[V] / sd(V) per seed:
      sigma = 0.025: 0.1657 / 0.0243 (sd of 5-seed mean 0.0109)
      sigma = 0.05:  0.1654 / 0.0485 (sd of 5-seed mean 0.0217)
      sigma = 0.1:   0.1681 / 0.0894 (sd of 5-seed mean 0.0400)
      sigma = 0.2:   0.2042 / 0.1386 (sd of 5-seed mean 0.0620)
    square E[V] / sd(V) per seed:
      sigma = 0.025: 0.1110 / 0.0247 (sd of 5-seed mean 0.0110)
      sigma = 0.05:  0.1113 / 0.0482 (sd of 5-seed mean 0.0216)
      sigma = 0.1:   0.1233 / 0.0805 (sd of 5-seed mean 0.0360)
      sigma = 0.2:   0.1779 / 0.1270 (sd of 5-seed mean 0.0568)

    quadrature sd ratios (the predictions the spread bars are
    set from -- NOT the naive linear 2x per doubling, which
    the fold falsifies at sigma = 0.2):
      sd(0.2) / sd(0.05):  2.86 honeycomb, 2.63 square
      sd(0.1) / sd(0.025): 3.68 honeycomb, 3.26 square
      sd(0.2) / sd(0.025): 5.70 honeycomb, 5.14 square
    quadrature mean rise E[V](0.2) - E[V](0.025):
      0.0385 honeycomb, 0.0669 square (the Jensen lift).

The V_min bands below are quadrature E[V](sigma) +/-
max(0.08, 3 * sd of the 5-seed mean), rounded outward to
two decimals: the 0.08 floor is the half-width of the
v0.1.2–v0.1.4 bands, and the 3-sigma term takes over at
sigma = 0.1 and 0.2 where the estimator scatter is large.
The quadrature is a normal approximation to log r, and it
UNDERestimates the lift at sigma = 0.2 (the robustness
groups below sit ~0.04 above the quadrature E[V] there) --
the 3-sigma margin covers that underestimate, stated here.

Transmission: the straight path has T = 0.5^8 *
prod(1 + eps_i) over 8 links, so E[T] / 0.5^8 = 1 exactly
(E[1 + eps] = 1) -- disorder adds scatter, not drift -- and
the relative sd of the 5-seed mean is sigma * sqrt(8) /
sqrt(5) = 1.2649 * sigma (0.032 / 0.063 / 0.126 / 0.253
across the grid). The transmission bands below are
[1 - 3 * 1.2649 * sigma, 1 + 3 * 1.2649 * sigma] per sigma:
[0.90, 1.10] / [0.81, 1.19] / [0.62, 1.38] / [0.24, 1.76],
rounded outward. The turn-cost slope is sigma-invariant
and exactly log(0.8): log T(m) = m * log(tau) + w * log(1 -
h) + sum log(1 + eps_i), and the claim machinery re-seeds
Random(s) per (m, seed), so the disorder sum is identical
across m -- the slope rows verify the sigma plumbing, not a
new physical effect, stated as such.

The mean rise (Jensen lift) is REPORTED, not barred. The
quadrature predicts a rise of 0.0385 (honeycomb) and 0.0669
(square) from sigma = 0.025 to 0.2, but the paired-difference
estimator -- the difference of two 5-seed means on the same
seeds -- has sd ~0.07, larger than the predicted rise, so
barring the rise would make the claim a coin flip. This is
the same reasoning as v0.1.1, which used drop-based bars
instead of strict monotonicity where the estimator was
unreliable. The rise is reported in claims (27) and (28)
with its quadrature prediction alongside, and a fall in the
mean V_min with sigma would be reported as a surprise, not
hidden.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0–v0.1.4. The pilot (a scratch
script in /tmp, re-implementing the law independently of
the package) was used ONLY to check directions, on seed 99,
for the sigma curves, the returns and the transmission
ratios. Pilot values on seed 99 (single seed, not the
frozen-seed mean):

    honeycomb curves dm 0..5:
      sigma = 0.025: 1.0000, 0.8671, 0.5144, 0.1940, 0.5439, 0.8788
      sigma = 0.05:  1.0000, 0.8679, 0.5210, 0.2226, 0.5538, 0.8812
      sigma = 0.1:   1.0000, 0.8705, 0.5379, 0.2812, 0.5766, 0.8867
      sigma = 0.2:   1.0000, 0.8797, 0.5887, 0.4064, 0.6349, 0.9007
    square curves dm 0..4:
      sigma = 0.025: 1.0000, 0.7096, 0.1398, 0.7203, 1.0000
      sigma = 0.05:  1.0000, 0.7117, 0.1689, 0.7244, 1.0000
      sigma = 0.1:   1.0000, 0.7179, 0.2290, 0.7345, 1.0000
      sigma = 0.2:   1.0000, 0.7401, 0.3588, 0.7633, 1.0000

    argmin = 3 (honeycomb) and 2 (square) at every sigma, on
    seed 99. V_min rises with sigma on this seed (honeycomb
    0.1940 / 0.2226 / 0.2812 / 0.4064; square 0.1398 / 0.1689 /
    0.2290 / 0.3588) -- the Jensen lift, larger on a single
    seed than the quadrature mean rise, as the per-seed sd
    predicts. Returns V = 1.000000 at every sigma, both
    lattices. Transmission relative to analytic 0.5^8 on
    seed 99: 0.9992 / 0.9959 / 0.9820 / 0.9252 -- centred at
    1, inside every band below. The sigma = 0.05 pilot
    values (0.2226 honeycomb, 0.1689 square) are the same
    seed-99 values the v0.1.4 pilot reported at w = 8, as
    they must be: w = 8, h = 0.5, sigma = 0.05 is the same
    configuration.

Robustness check, seeds 1..10 (not frozen, not second
seeds): per-seed V_min at each sigma, grouped 1..5 and
6..10, to calibrate how noisy a 5-seed sample sd and its
ratios are BEFORE freezing the spread bars. The sd ordering
sd(0.025) < sd(0.05) < sd(0.1) < sd(0.2) held in all four
group-lattice combinations. Observed ratios: sd(0.2) /
sd(0.05) = 3.48 / 2.84 (honeycomb groups) and 3.22 / 2.65
(square groups); sd(0.1) / sd(0.025) = 4.18 / 3.91 and
4.20 / 3.36; sd(0.2) / sd(0.025) = 7.05 / 5.63 and 6.53 /
5.25. Observed mean rises V_min(0.2) - V_min(0.025):
0.0734 / 0.0682 (honeycomb) and 0.0984 / 0.0929 (square).
Transmission 5-seed mean ratios on the same groups:
0.9964 / 1.0247 (sigma = 0.025), 0.9927 / 1.0555 (0.05),
0.9852 / 1.1377 (0.1), 0.9726 / 1.4017 (0.2) -- all inside
the bands below, the sigma = 0.2 second group sitting
closest to its upper edge (distance 0.36), the skew of the
product distribution showing as predicted. The ratio bars
below are the quadrature ratios with margins at least as
wide as the observed robustness scatter (lower edges ~30%
below the lowest observed ratio, upper edges ~40% above
the highest observed ratio).

Disclosure: the pilot used seed 99 ONLY for directions, and
seeds 1..10 ONLY for the estimator-noise calibration above.
No frozen-seed or second-seed value was printed or seen
before the bars below were frozen. The bars below were set
from the analytic predictions (quadrature) with the margins
derived above, not tuned to the pilot numbers.

## Claims (27)–(31), directions, bars

### (27) sigma-sweep honeycomb visibility
Direction: the minimum stays at dm = 3 for every sigma
(position set by phase, not by disorder strength), and its
depth follows the quadrature prediction -- near the analytic
value at low sigma, lifted by the Jensen effect at sigma =
0.2. Bars: argmin of the dm 0..5 curve = 3 for each sigma
in {0.025, 0.05, 0.1, 0.2} (8-step paths, w = 8, h = 0.5);
V_min in the per-sigma bands sigma = 0.025: [0.08, 0.25],
sigma = 0.05: [0.08, 0.25], sigma = 0.1: [0.04, 0.29],
sigma = 0.2: [0.01, 0.40] (quadrature E[V] 0.1657 / 0.1654
/ 0.1681 / 0.2042); return |V(dm = 6) - 1| <= 1e-6 for each
sigma (measured on the same 8-step paths). Reported, not
barred: the mean rise V_min(0.2) - V_min(0.025), quadrature
prediction 0.0385 (see the note above). Hand computation
(no disorder): V_min = (1 - 0.8^1.5) / (1 + 0.8^1.5) =
0.1658, the same at every sigma; at sigma = 0 the curve is
the analytic curve exactly.

### (28) sigma-sweep square visibility
Direction: the minimum stays at dm = 2 for every sigma,
and its depth follows the quadrature prediction. Bars:
argmin of the dm 0..4 curve = 2 for each sigma; V_min in
the per-sigma bands sigma = 0.025: [0.03, 0.20], sigma =
0.05: [0.03, 0.20], sigma = 0.1: [0.01, 0.24], sigma = 0.2:
[0.00, 0.35] (quadrature E[V] 0.1110 / 0.1113 / 0.1233 /
0.1779); return |V(dm = 4) - 1| <= 1e-6 for each sigma.
Reported, not barred: the mean rise V_min(0.2) -
V_min(0.025), quadrature prediction 0.0669. Hand
computation (no disorder): V_min = (1 - 0.8) / (1 + 0.8) =
0.1111, the same at every sigma.

### (29) Spread scaling: the per-seed sd of V_min grows with sigma
Direction: the spread of V_min across seeds grows with
sigma following the quadrature scaling -- this is the test
of whether the frozen-vs-second-seed contrast of the w
sweep was luck or law. The spread is the sample sd (ddof =
1) of the per-seed V at the minimum (dm = 3 honeycomb,
dm = 2 square) across the 5 frozen seeds, per sigma, per
lattice. Bars: the ordering sd(0.025) < sd(0.05) <
sd(0.1) < sd(0.2) holds on BOTH lattices, AND the ratios
sd(0.2) / sd(0.05) in [1.8, 5.0], sd(0.1) / sd(0.025) in
[2.2, 6.0], sd(0.2) / sd(0.025) in [3.5, 10.0], on BOTH
lattices (quadrature predictions 2.86 / 2.63, 3.68 / 3.26,
5.70 / 5.14 honeycomb / square). The ratios are computed
from the same 5 seeds at both sigmas (paired draws), which
is why the bars are tighter than independent-sample
F-intervals would allow -- the robustness check above is
the evidence for that tightness.

### (30) sigma-sweep transmission: disorder adds scatter, not drift
Direction: absolute transmission stays centred on the
analytic 0.5^8 at every sigma -- the mean ratio does not
drift with sigma, while its scatter grows -- and the
turn-cost slope stays log(0.8). Bars: mean straight-path
transmission over frozen seeds (honeycomb, on 8-step
paths): for sigma in {0.025, 0.05, 0.1, 0.2}, the measured
ratio T(sigma) / 0.5^8 is within [0.90, 1.10] / [0.81,
1.19] / [0.62, 1.38] / [0.24, 1.76] respectively (the
[1 - 3 * 1.2649 * sigma, 1 + 3 * 1.2649 * sigma] bands,
rounded outward); turn-cost slope: for each sigma,
|slope - log(0.8)| <= 0.05 and R^2 >= 0.90, mean over
frozen seeds, m = 0..5 (honeycomb; the square fits use the
same draws and the same law, so they replicate the
honeycomb fits exactly -- reported as a replication, not
an independent measurement). Hand computation (no
disorder): T(straight, sigma) = 0.5^8 at every sigma.

### (31) Separation (position stays put while the spread grows)
Direction: the disorder strength separates cleanly from
the interference: position (argmin) stays put on both
lattices at every sigma, while the per-seed spread of the
depth grows with sigma as predicted and transmission stays
centred on the analytic value. Bars: argmin honeycomb = 3
and argmin square = 2 at every sigma in {0.025, 0.05, 0.1,
0.2} (8 argmins total), AND the spread ordering and ratio
bars of claim (29), AND the transmission ratio bands of
claim (30) (same bars as claims 27, 28, 29, 30). This claim
COMBINES the numbers of claims (27), (28), (29) and (30);
it is not an independent measurement, stated as such (like
claim 26, which combines claims 23, 24 and 25).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (sigma curves on
  both lattices, claims 27 and 28, the claim 29 spread
  scaling, and the claim 30 transmission ratios) on seeds
  {43, 8, 1235, 2027, 2719}: report mean and spread against
  the frozen-seed run, especially for the near-cancellation
  V_min values and the sigma = 0.2 spread ratios.
- One swept row recomputed by hand (V of straight + 3-turn
  honeycomb path at sigma = 0.1, no disorder: 0.1658) and
  compared with the helper output.
- Baseline check: the sigma machinery at sigma = 0.05 must
  reproduce the v0.1.4 numbers exactly (the sigma = 0.05 row
  equals the w = 8 row of claims 23, 24 and 25; claims 2, 3,
  9, 10, 11, 15, 16, 19, 20 unchanged in the final run).

---

# Preregistration addendum — v0.1.6: the 20-seed sigma-depth run

Written BEFORE the v0.1.6 final run. Claims (1)–(31), their bars
and their v0.1.0–v0.1.5 results are untouched; the 20-seed work is
new claims (32)–(36). Same settings tau = 0.8, h = 0.5, w = 8, on
the same 8-step paths the sigma sweep used. The sweep is sigma in
{0.025, 0.05, 0.1, 0.2} on BOTH lattices, on TWENTY frozen seeds.

## Why this run exists, and the seed-set choice

The v0.1.5 sigma sweep left the mean rise (Jensen lift) REPORTED,
not barred: the quadrature predicts a rise of E[V](0.2) -
E[V](0.025) = 0.0385 (honeycomb) and 0.0669 (square), but the
paired-difference estimator on 5 seeds has sd ~0.07, larger than
the predicted rise, so barring it would have made the claim a
coin flip. The post-run 100-seed check (seeds 1–100, run after
the frozen evaluation to diagnose the contrast, not part of any
claim) then gave rises +0.0384 / +0.0702 -- at the quadrature
value -- proving the lift is real and the frozen-vs-second
contrast was luck, not law. This run converts that diagnosis
into a claim: with 20 seeds the sd of the paired-difference mean
falls to ~0.03, so the rise bars below become a real test
instead of a coin flip.

Seed-set honesty, decided here before measuring. The 100-seed
diagnostic already saw seeds 1–100, and the frozen and second
sets {42, 7, 1234, 2026, 2718} and {43, 8, 1235, 2027, 2719}
are inside that range. The 20 frozen seeds are therefore
101–120: unseen by every prior run in this package (pilot,
frozen, second, robustness groups, and the 100-seed diagnostic
alike). The alternative -- formalising the 100-seed check
itself as the claim -- is REJECTED here, with reasons: the
100-seed values were already seen before any bar was written,
so barring them would be post-hoc; a fresh 20-seed set is a
genuine prospective test, and its 20-seed mean is the
estimator the bars are built for. The package's standing
second-seed repeat is kept: a further 20 fresh seeds, 121–140,
also unseen by every prior run, reported against the same
bars (like every previous version's repeat). Pilot seed: 99,
as in v0.1.0–v0.1.5; its values are the same ones the v0.1.5
pilot already reported, and it is used for directions only.

## Analytic predictions (re-derived from the model, no disorder)

The quadrature of v0.1.5 stands unchanged (deterministic Simpson
quadrature over x ~ N(x0, s^2) of V(x) = |tanh(x / 2)|, s = 2 *
sigma at w = 8; re-derived in the v0.1.6 pilot, same numbers):

    honeycomb E[V] / sd(V) per seed:
      sigma = 0.025: 0.1657 / 0.0243 (sd of 20-seed mean 0.0054)
      sigma = 0.05:  0.1654 / 0.0485 (sd of 20-seed mean 0.0108)
      sigma = 0.1:   0.1681 / 0.0894 (sd of 20-seed mean 0.0200)
      sigma = 0.2:   0.2042 / 0.1386 (sd of 20-seed mean 0.0310)
    square E[V] / sd(V) per seed:
      sigma = 0.025: 0.1110 / 0.0247 (sd of 20-seed mean 0.0055)
      sigma = 0.05:  0.1113 / 0.0482 (sd of 20-seed mean 0.0108)
      sigma = 0.1:   0.1233 / 0.0805 (sd of 20-seed mean 0.0180)
      sigma = 0.2:   0.1779 / 0.1270 (sd of 20-seed mean 0.0284)

    quadrature sd ratios: sd(0.2)/sd(0.05) = 2.86 / 2.63,
    sd(0.1)/sd(0.025) = 3.68 / 3.26, sd(0.2)/sd(0.025) = 5.70 /
    5.14 (honeycomb / square). The 100-seed diagnostic ratios
    (3.08 / 3.77 / 6.15 honeycomb, 2.83 / 3.41 / 5.64 square)
    agree with the quadrature within ~10% and sit inside the
    bars below.
    quadrature mean rise E[V](0.2) - E[V](0.025):
      0.0385 honeycomb, 0.0669 square (the Jensen lift).

The rise bars are set from the PAIRED-difference estimator,
not from the independent-means sd. The draws are paired
across sigma: for a fixed seed the same underlying standard
normals are scaled by sigma (superposition.transmission draws
eps ~ N(0, sigma) from the same Random(s) stream), so the
per-seed rise D(z) = V(0.2; z) - V(0.025; z) on the same
standard normal z has E[D] = 0.0384 / 0.0669 and sd(D) =
0.1206 / 0.1136 per seed (deterministic quadrature over z ~
N(0, 1), computed in the pilot) -- so the sd of the 20-seed
mean of D is 0.0270 (honeycomb) and 0.0254 (square). The rise
bars below are therefore real tests: honeycomb [0.00, 0.10]
sits 1.4 sigma below and 2.3 sigma above the predicted
+0.0385; square [0.02, 0.12] sits 1.8 sigma below and 2.1
sigma above the predicted +0.0669. A negative honeycomb rise
or a square rise below 0.02 would FAIL the claim -- a genuine
surprise, not a coin flip, and recorded as such.

The V_min bands below are quadrature E[V](sigma) +/-
max(0.08, 3 * sd of the 20-seed mean), rounded outward to
two decimals -- the SAME construction as v0.1.5, with the
20-seed sd (half the 5-seed sd) in place of the 5-seed sd,
so the bands are tighter exactly where the estimator is
tighter: honeycomb [0.08, 0.25] / [0.08, 0.25] / [0.08, 0.25]
/ [0.11, 0.30]; square [0.03, 0.20] / [0.03, 0.20] / [0.04,
0.21] / [0.09, 0.27]. The 0.08 floor is the half-width of
the v0.1.2–v0.1.4 bands, as in v0.1.5.

The spread-ratio bars below are the quadrature ratios with
margins at least as wide as the estimator noise: a sample sd
at n = 20 has relative sd ~1 / sqrt(2 * 19) = 0.16, so a
ratio of two sds carries ~0.23 relative sd (conservative --
the paired draws tighten it further), and the bars sit
~1.3–2.3 sigma from the quadrature values on each side:
sd(0.2)/sd(0.05) in [2.0, 4.0], sd(0.1)/sd(0.025) in
[2.6, 5.0], sd(0.2)/sd(0.025) in [4.0, 8.0], on BOTH
lattices. The 100-seed diagnostic ratios above sit inside
every bar.

Transmission: the v0.1.5 repeat FAIL (5-seed mean ratio
1.8080 at sigma = 0.2 against the frozen upper edge 1.76)
showed the 3-sigma NORMAL-approximation band under-covers
the skewed upper tail of a 5-seed product mean. Claim (35)
below is a NEW claim with its OWN band, derived from the
EXACT product variance -- never a moved bar: claim (30)'s
bands stay frozen, its verdict stays PASS, and the v0.1.5
repeat FAIL stays recorded in the README and the tests. The
straight path has T = 0.5^8 * prod(1 + eps_i) over 8 links,
so the ratio R = mean over seeds of prod(1 + eps_i) has
E[R] = 1 exactly and Var(prod) = (1 + sigma^2)^8 - 1, so
the sd of the 20-seed mean is sqrt((1 + sigma^2)^8 - 1) /
sqrt(20): 0.0158 / 0.0318 / 0.0644 / 0.1358 for sigma =
0.025 / 0.05 / 0.1 / 0.2. The claim (35) bands are
[1 - 3 * sd, 1 + 3 * sd], rounded outward: [0.95, 1.05] /
[0.90, 1.10] / [0.80, 1.20] / [0.59, 1.41]. The skew is
handled by the sample size, stated here: the product's
skewness is ~2.05, so a 20-seed mean carries skew ~0.46
(against ~0.92 for a 5-seed mean), and the Edgeworth
upper-tail exceedance of the +3 sigma edge is ~0.4% (against
~2–3% at n = 5, which is what bit the v0.1.5 repeat) --
the band's coverage is a genuine ~99.5% two-sided, not the
nominal 3 sigma of a skewed 5-seed mean. The turn-cost
slope is sigma-invariant and exactly log(0.8), as in v0.1.5:
the claim machinery re-seeds Random(s) per (m, seed), so
the disorder sum is identical across m.

## Pilot (seed 99 only)

Pilot seed: 99, as in v0.1.0–v0.1.5. The pilot (a scratch
script in /tmp, re-implementing the law independently of
the package) was used ONLY to check directions, on seed 99,
for the sigma curves, the returns and the transmission
ratios, and to compute the deterministic quadrature numbers
above (no seeds). Pilot values on seed 99 (single seed, not
the frozen-seed mean) -- identical to the v0.1.5 pilot, as
they must be (same configuration, same seed):

    honeycomb V_min per sigma: 0.1940 / 0.2226 / 0.2812 / 0.4064
      (rise 0.2124); returns 1.000000 at every sigma;
      transmission ratios 0.9992 / 0.9959 / 0.9820 / 0.9252
    square V_min per sigma: 0.1398 / 0.1689 / 0.2290 / 0.3588
      (rise 0.2190); returns 1.000000 at every sigma;
      transmission ratios 0.9992 / 0.9959 / 0.9820 / 0.9252

    argmin = 3 (honeycomb) and 2 (square) at every sigma, on
    seed 99. V_min rises with sigma on this seed -- the Jensen
    lift, larger on a single seed than the quadrature mean
    rise, as the per-seed sd predicts.

Disclosure: the pilot used seed 99 ONLY for directions, and
deterministic quadrature for the estimator statistics above.
No frozen-seed (101–120) or repeat-seed (121–140) value was
printed or seen before the bars below were frozen. The bars
below were set from the analytic predictions (quadrature)
with the margins derived above, not tuned to the pilot
numbers: the rise bars are ~1.4–2.3 sigma from the
quadrature predictions; the V_min bands are the v0.1.5
construction with the 20-seed estimator sd; the spread-ratio
bars are ~1.3–2.3 sigma from the quadrature ratios; the
transmission bands are exact 3-sigma bands of the 20-seed
product mean.

## Claims (32)–(36), directions, bars

### (32) 20-seed honeycomb: the Jensen lift is real
Direction: on 20 fresh seeds the mean V_min at dm = 3 rises
with sigma from 0.025 to 0.2 by the quadrature amount --
the lift the 5-seed frozen mean could not show and the
second-seed mean overshot. Bars: argmin of the dm 0..5
curve = 3 for each sigma in {0.025, 0.05, 0.1, 0.2}
(8-step paths, w = 8, h = 0.5, seeds 101–120); V_min in
the per-sigma bands sigma = 0.025: [0.08, 0.25], sigma =
0.05: [0.08, 0.25], sigma = 0.1: [0.08, 0.25], sigma =
0.2: [0.11, 0.30] (quadrature E[V] 0.1657 / 0.1654 /
0.1681 / 0.2042); return |V(dm = 6) - 1| <= 1e-6 for each
sigma (measured on the same 8-step paths); the mean rise
V_min(0.2) - V_min(0.025) in [0.00, 0.10] (quadrature
prediction 0.0385, paired-difference sd of the 20-seed
mean 0.0270). Hand computation (no disorder): V_min =
(1 - 0.8^1.5) / (1 + 0.8^1.5) = 0.1658, the same at every
sigma; at sigma = 0 the curve is the analytic curve
exactly.

### (33) 20-seed square: the Jensen lift is real
Direction: on 20 fresh seeds the mean V_min at dm = 2 rises
with sigma by the quadrature amount. Bars: argmin of the
dm 0..4 curve = 2 for each sigma; V_min in the per-sigma
bands sigma = 0.025: [0.03, 0.20], sigma = 0.05: [0.03,
0.20], sigma = 0.1: [0.04, 0.21], sigma = 0.2: [0.09, 0.27]
(quadrature E[V] 0.1110 / 0.1113 / 0.1233 / 0.1779);
return |V(dm = 4) - 1| <= 1e-6 for each sigma; the mean
rise V_min(0.2) - V_min(0.025) in [0.02, 0.12]
(quadrature prediction 0.0669, paired-difference sd of the
20-seed mean 0.0254). Hand computation (no disorder):
V_min = (1 - 0.8) / (1 + 0.8) = 0.1111, the same at every
sigma.

### (34) 20-seed spread scaling: the sd ratios hold tighter
Direction: with 20 seeds the per-seed sd of V_min grows
with sigma following the quadrature scaling, and the
tighter 20-seed estimator lets the ratio bars tighten
accordingly -- the spread law survives its sharper test.
The spread is the sample sd (ddof = 1) of the per-seed V
at the minimum (dm = 3 honeycomb, dm = 2 square) across
the 20 frozen seeds, per sigma, per lattice. Bars: the
ordering sd(0.025) < sd(0.05) < sd(0.1) < sd(0.2) holds
on BOTH lattices, AND the ratios sd(0.2) / sd(0.05) in
[2.0, 4.0], sd(0.1) / sd(0.025) in [2.6, 5.0], sd(0.2) /
sd(0.025) in [4.0, 8.0], on BOTH lattices (quadrature
predictions 2.86 / 2.63, 3.68 / 3.26, 5.70 / 5.14
honeycomb / square). The ratios are computed from the same
20 seeds at both sigmas (paired draws).

### (35) 20-seed transmission: disorder adds scatter, not drift
Direction: on 20 fresh seeds the mean transmission stays
centred on the analytic 0.5^8 at every sigma, inside the
NEW exact-variance 3-sigma bands -- the v0.1.5 repeat FAIL
is addressed by the sample size and the exact band, not by
moving any bar -- and the turn-cost slope stays log(0.8).
Bars: mean straight-path transmission over the 20 frozen
seeds (honeycomb, on 8-step paths): for sigma in {0.025,
0.05, 0.1, 0.2}, the measured ratio T(sigma) / 0.5^8 is
within [0.95, 1.05] / [0.90, 1.10] / [0.80, 1.20] /
[0.59, 1.41] respectively (the [1 - 3 * sd, 1 + 3 * sd]
bands with sd = sqrt((1 + sigma^2)^8 - 1) / sqrt(20),
rounded outward); turn-cost slope: for each sigma,
|slope - log(0.8)| <= 0.05 and R^2 >= 0.90, mean over the
20 frozen seeds, m = 0..5 (honeycomb; the square fits use
the same draws and the same law, so they replicate the
honeycomb fits exactly -- reported as a replication, not
an independent measurement). Hand computation (no
disorder): T(straight, sigma) = 0.5^8 at every sigma.
NOTE: these bands are NEW (claim 35 only). Claim (30)'s
bands ([0.90, 1.10] / [0.81, 1.19] / [0.62, 1.38] /
[0.24, 1.76]) are frozen and unchanged, and the v0.1.5
repeat FAIL at sigma = 0.2 stays recorded.

### (36) Separation (the lift is real, the position still stays put)
Direction: the Jensen lift is a real mean effect on 20 fresh
seeds on both lattices, while the position (argmin) still
stays put at every sigma, the spread still grows as
predicted, and transmission still stays centred on the
analytic value. Bars: argmin honeycomb = 3 and argmin
square = 2 at every sigma in {0.025, 0.05, 0.1, 0.2} (8
argmins total), AND the mean rises inside [0.00, 0.10]
(honeycomb) and [0.02, 0.12] (square), AND the spread
ordering and ratio bars of claim (34), AND the
transmission ratio bands of claim (35) (same bars as
claims 32, 33, 34, 35). This claim COMBINES the numbers of
claims (32), (33), (34) and (35); it is not an independent
measurement, stated as such (like claim 31, which combines
claims 27, 28, 29 and 30).

## Robustness to be reported

- Distance from each measured value to its nearest bar.
- Second-seed repeat of the headline sweeps (the 20-seed
  curves on both lattices, claims 32 and 33, the claim 34
  spread scaling, and the claim 35 transmission ratios) on
  20 fresh seeds 121–140: report mean and spread against
  the frozen-seed run, especially for the near-cancellation
  V_min values, the mean rises, and the sigma = 0.2
  transmission ratio. The repeat is checked against the
  SAME bars as the frozen run (like every previous
  version's repeat).
- One swept row recomputed by hand (V of straight + 3-turn
  honeycomb path at sigma = 0.1, no disorder: 0.1658) and
  compared with the helper output.
- Baseline check: claims (1)–(31) must reproduce their
  v0.1.5 values exactly -- the 20-seed machinery touches
  none of them (the new claims call the existing helpers
  with a different seed tuple only).

## What v0.1.6 does NOT claim

The 20-seed run is a geometry test of the toy: it converts
the v0.1.5 post-run diagnosis (the Jensen lift is real; five
seeds are a noisy estimator of a near-cancellation's depth)
into a preregistered claim on fresh seeds. No sigma result
is a microtubule claim, and no sigma value is a physical
constant of any real system. All v0.1.0–v0.1.5 limits still
apply: classical wave toy, no claim about consciousness,
Orch OR, or coherence in a living brain.
