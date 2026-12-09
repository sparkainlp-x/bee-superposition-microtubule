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

v0.1.3 sweeps the barrier height h in {0.0, 0.25, 0.5, 0.75} on
BOTH lattices, separating the barrier height from the
interference: the visibility minimum STAYS PUT (dm = 3 honeycomb,
dm = 2 square, at every h) AND its DEPTH STAYS PUT (honeycomb
V_min 0.150 / 0.164 / 0.164 / 0.164, square V_min 0.095 / 0.109 /
0.109 / 0.109) — V_min is h-invariant, because the (1 - h)^w
factor is common to both interfering paths and cancels in the
visibility ratio — while absolute transmission FALLS as (1 - h)^6
(ratios 0.189 / 0.0166 / 0.000260 for h = 0.25 / 0.5 / 0.75). The
barrier cuts the magnitude, not the geometry.

v0.1.5 sweeps the disorder strength sigma in {0.025, 0.05, 0.1, 0.2}
at fixed w = 8, h = 0.5, tau = 0.8 on BOTH lattices, on the same
8-step paths the w sweep used, isolating the sigma-dependence the
w sweep could only hint at: the w sweep showed disorder growth
exists (frozen-seed V_min spread 0.010 across w; second-seed spread
0.057, V_min rising with w), and the analytic derivation predicts
per-seed sd(V) proportional to sigma * sqrt(w). On the frozen seeds
the visibility minimum STAYS PUT (dm = 3 honeycomb, dm = 2 square,
at every sigma) AND its depth stays FLAT (honeycomb V_min 0.165 /
0.165 / 0.164 / 0.163, square V_min 0.111 / 0.110 / 0.109 / 0.108;
the mean rise is -0.0024 / -0.0021, against quadrature predictions
of +0.0385 / +0.0669 — reported, not barred, because the
paired-difference estimator's sd exceeds the predicted rise) —
while the per-seed SPREAD grows with sigma exactly as predicted
(honeycomb sd 0.0115 / 0.0228 / 0.0448 / 0.0869, square sd 0.0117 /
0.0231 / 0.0456 / 0.0884; ratios sd(0.2)/sd(0.05) = 3.82, sd(0.1)/
sd(0.025) = 3.91, sd(0.2)/sd(0.025) = 7.57 on both lattices) and
transmission stays centred on the analytic 0.5^8 (ratios 1.02 /
1.04 / 1.09 / 1.17). The second-seed repeat shows the opposite
face of the same law: V_min rises steeply with sigma (honeycomb
0.195 / 0.223 / 0.277 / 0.377, square 0.141 / 0.169 / 0.225 /
0.329; rises +0.182 / +0.188) — the two 5-seed sets straddle the
true mean, which a 100-seed check pins at the quadrature value
(rises +0.0384 / +0.0702). The frozen-vs-second contrast the w
sweep left open was luck, not law: five seeds are a noisy
estimator of a near-cancellation's depth. The disorder strength
separates cleanly from the interference: it moves the spread, not
the position, and not the mean depth.

v0.1.6 runs the same sigma sweep on 20 fresh frozen seeds
(101–120, unseen by every prior run) with the mean V_min rise
BARRED at last ([0.00, 0.10] honeycomb, [0.02, 0.12] square): the
lift is real — honeycomb rise +0.0078 (bar held by 0.0078, the
closest call in the run), square rise +0.0481, both inside their
bars — and the per-seed sds land almost exactly on the quadrature
values (honeycomb 0.0243 / 0.0482 / 0.0911 / 0.1451, square 0.0247
/ 0.0490 / 0.0814 / 0.1286), where the 5-seed frozen set ran at
half the true sd. Transmission stays centred on the analytic 0.5^8
inside NEW exact-variance 3-sigma bands of the 20-seed product
mean (1.0003 / 0.9997 / 0.9963 / 0.9832) — a new claim with a new
band, never a moved bar; claim (30)'s bands stay frozen and the
v0.1.5 repeat FAIL stays recorded. A 20-seed repeat on seeds
121–140 passes every check (rises +0.0422 / +0.0787, both closer
to the quadrature predictions than the frozen set), and the pooled
40-seed rises (+0.0250 / +0.0634) sit close to the quadrature
values (+0.0385 / +0.0669).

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

## Measured claims (v0.1.3) — the barrier-height (h) sweep

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same frozen seeds {42, 7, 1234, 2026, 2718}, same
settings tau = 0.8, w = 6, path length 6 steps (7 steps only for the
honeycomb return at dm = 6, as in claim 11). 111/111 tests pass.
**22/22 claims pass** (claims 1–18 above unchanged and still
passing, reproduced exactly at the h = 0.5 row).

| Claim | Result |
|---|---|
| (19) h-sweep honeycomb visibility: minimum stays at dm = 3 and its depth does not move with h | **PASS** — curves dm 0..5: h = 0.0: 1.000, 0.866, 0.508, 0.150, 0.531, 0.876; h = 0.25 / 0.5 / 0.75: 1.000, 0.867, 0.510, 0.164, 0.535, 0.877 (identical to each other, as the exact cancellation predicts). Argmin = 3 at every h; V_min = 0.1500 / 0.1639 / 0.1639 / 0.1639 (analytic 0.1658, band [0.08, 0.28]); spread across h = 0.0139 (bar ≤ 0.10, distance 0.0861); return V(dm = 6) = 1.0000 at every h (bar \|V − 1\| ≤ 1e-6). The h = 0 value sits below the analytic value, as the preregistration predicted from the T clamp (straight-path T is clipped at 1 on ~half the draws at h = 0) |
| (20) h-sweep square visibility: minimum stays at dm = 2 and its depth does not move with h | **PASS** — curves dm 0..4: h = 0.0: 1.000, 0.708, 0.095, 0.716, 1.000; h = 0.25 / 0.5 / 0.75: 1.000, 0.709, 0.109, 0.717, 1.000. Argmin = 2 at every h; V_min = 0.0952 / 0.1093 / 0.1093 / 0.1093 (analytic 0.1111, band [0.03, 0.22]); spread across h = 0.0141 (bar ≤ 0.10, distance 0.0859); return V(dm = 4) = 1.0000 at every h (bar \|V − 1\| ≤ 1e-6) |
| (21) h-sweep transmission scaling: absolute transmission falls as (1 − h)^6, turn-cost slope stays log(0.8) | **PASS** — T(straight, h = 0) = 0.9721; T(h)/T(0) = 0.189231 / 0.016613 / 0.000260 for h = 0.25 / 0.5 / 0.75 (analytic 0.177979 / 0.015625 / 0.000244, relative 1.0632 each — the h = 0 clamp lifts every ratio by 6.3%, inside the [0.85, 1.20] bar, distance 0.1368); slopes −0.2150 at h = 0 (R² = 0.9981 — the clamp again, distance 0.0419 to the 0.05 bar) and −0.2231, R² = 1.0000 at h = 0.25 / 0.5 / 0.75, on both lattices (the square fits replicate the honeycomb fits exactly: same draws, same law) |
| (22) Separation: position and depth stay put while transmission falls | **PASS** — honeycomb argmins {0.0: 3, 0.25: 3, 0.5: 3, 0.75: 3}, square argmins {0.0: 2, 0.25: 2, 0.5: 2, 0.75: 2}; V_min spreads 0.0139 (honeycomb) and 0.0141 (square); transmission ratios as in claim (21). This claim COMBINES claims (19), (20) and (21); it is not an independent measurement, stated as such |

### Second-seed repeat (h headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- h honeycomb visibility: **PASS** — V_min per h 0.1723 / 0.2034 / 0.2034 / 0.2034 (frozen-seed 0.1500 / 0.1639 / 0.1639 / 0.1639; spreads 0.0223, 0.0395, 0.0395, 0.0395); argmins 3 at every h; spread 0.0311 (frozen-seed 0.0139).
- h square visibility: **PASS** — V_min per h 0.1177 / 0.1494 / 0.1494 / 0.1494 (frozen-seed 0.0952 / 0.1093 / 0.1093 / 0.1093; spreads 0.0225, 0.0401, 0.0401, 0.0401); argmins 2 at every h; spread 0.0317 (frozen-seed 0.0141).
- h transmission: **PASS** — T(h)/T(0) = 0.203407 / 0.017857 / 0.000279 (frozen-seed 0.189231 / 0.016613 / 0.000260); relative 1.1429 each — the h = 0 clamp lift is larger on these seeds (14.3%), still inside the [0.85, 1.20] bar, distance 0.0571, the closest call in the repeat.
- Note: V_min is a near-cancellation, so disorder moves it from the analytic value on every seed, and the second-seed values sit higher still (frozen-seed honeycomb h = 0.5: 0.1639, essentially at the analytic 0.1658; second-seed honeycomb h = 0.5: 0.2034). The verdicts are unchanged — the bands and spread bars were set wide enough to hold this — but V_min remains the least stable number in the package, reported, not hidden.

## Measured claims (v0.1.4) — the barrier-width (w) sweep

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same frozen seeds {42, 7, 1234, 2026, 2718}, same
settings tau = 0.8, h = 0.5, path length 8 steps (so every w in
{0, 2, 4, 6, 8} is a real block of w links; barrier_links clamps
w to the edge count, so w = 8 on 6-step paths would be identical
to w = 6). 124/124 tests pass.
**26/26 claims pass** (claims 1–22 above unchanged and still
passing, reproduced exactly at the w = 6 row).

| Claim | Result |
|---|---|
| (23) w-sweep honeycomb visibility: minimum stays at dm = 3 and its depth moves only by disorder growth | **PASS** — curves dm 0..5: w = 0: 1.000, 0.866, 0.509, 0.166, 0.535, 0.877; w = 2: 1.000, 0.867, 0.511, 0.174, 0.538, 0.877; w = 4: 1.000, 0.867, 0.511, 0.174, 0.538, 0.877; w = 6: 1.000, 0.867, 0.510, 0.164, 0.535, 0.877; w = 8: 1.000, 0.867, 0.509, 0.165, 0.535, 0.877. Argmin = 3 at every w; V_min = 0.1658 / 0.1736 / 0.1739 / 0.1639 / 0.1647 (analytic 0.1658, band [0.08, 0.28]); spread across w = 0.0100 (bar ≤ 0.10, distance 0.0900); return V(dm = 6) = 1.0000 at every w (bar \|V − 1\| ≤ 1e-6). The w = 0 curve is the analytic curve exactly (no disorder draws at w = 0) |
| (24) w-sweep square visibility: minimum stays at dm = 2 and its depth moves only by disorder growth | **PASS** — curves dm 0..4: w = 0: 1.000, 0.708, 0.111, 0.717, 1.000; w = 2: 1.000, 0.709, 0.119, 0.718, 1.000; w = 4: 1.000, 0.709, 0.119, 0.718, 1.000; w = 6: 1.000, 0.709, 0.109, 0.717, 1.000; w = 8: 1.000, 0.708, 0.110, 0.717, 1.000. Argmin = 2 at every w; V_min = 0.1111 / 0.1191 / 0.1194 / 0.1093 / 0.1100 (analytic 0.1111, band [0.03, 0.22]); spread across w = 0.0101 (bar ≤ 0.10, distance 0.0899); return V(dm = 4) = 1.0000 at every w (bar \|V − 1\| ≤ 1e-6) |
| (25) w-sweep transmission scaling: absolute transmission falls as 0.5^w, turn-cost slope stays log(0.8) | **PASS** — T(straight, w = 0) = 1.0000 exactly; T(w)/T(0) = 0.258728 / 0.064864 / 0.016150 / 0.004074 for w = 2 / 4 / 6 / 8 (analytic 0.25 / 0.0625 / 0.015625 / 0.00390625, relative 1.0349 / 1.0378 / 1.0336 / 1.0428, inside the [0.80, 1.25] bar, distance 0.2072); slopes −0.2231, R² = 1.0000 at every w, on both lattices (the square fits replicate the honeycomb fits exactly: same draws, same law) |
| (26) Separation: position and depth show no systematic w-dependence while transmission falls | **PASS** — honeycomb argmins {0: 3, 2: 3, 4: 3, 6: 3, 8: 3}, square argmins {0: 2, 2: 2, 4: 2, 6: 2, 8: 2}; V_min spreads 0.0100 (honeycomb) and 0.0101 (square); transmission ratios as in claim (25). This claim COMBINES claims (23), (24) and (25); it is not an independent measurement, stated as such |

### Second-seed repeat (w headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- w honeycomb visibility: **PASS** — V_min per w 0.1658 / 0.1663 / 0.1835 / 0.2034 / 0.2228 (frozen-seed 0.1658 / 0.1736 / 0.1739 / 0.1639 / 0.1647; per-w spreads 0.0000, 0.0074, 0.0096, 0.0395, 0.0582); argmins 3 at every w; spread 0.0570 (frozen-seed 0.0100).
- w square visibility: **PASS** — V_min per w 0.1111 / 0.1116 / 0.1292 / 0.1494 / 0.1693 (frozen-seed 0.1111 / 0.1191 / 0.1194 / 0.1093 / 0.1100; per-w spreads 0.0000, 0.0075, 0.0099, 0.0401, 0.0593); argmins 2 at every w; spread 0.0582 (frozen-seed 0.0101).
- w transmission: **PASS** — T(w)/T(0) = 0.264776 / 0.070006 / 0.017857 / 0.004549 (frozen-seed 0.258728 / 0.064864 / 0.016150 / 0.004074); relative 1.0591 / 1.1201 / 1.1429 / 1.1646 — the relative ratios rise with w on these seeds (the disorder product grows with the link count), still inside the [0.80, 1.25] bar, distance 0.0854, the closest call in the repeat.
- Note: the contrast between the two seed sets is the honest story of this sweep. On the frozen seeds V_min barely moves with w (spread 0.010); on the second seeds it rises monotonically with w (spread 0.057) — exactly the disorder growth the analytic derivation predicts (per-seed sd 0.0172 × √w, Jensen lift on a near-cancellation). The w = 6 second-seed values (0.2034 / 0.1494) are the same values the h sweep's second-seed repeat reported, as they must be: w = 6, h = 0.5 is the same configuration. Both seed sets pass every bar — but V_min remains the least stable number in the package, reported, not hidden.

## Measured claims (v0.1.5) — the disorder-strength (sigma) sweep

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same frozen seeds {42, 7, 1234, 2026, 2718}, same
settings tau = 0.8, h = 0.5, w = 8, path length 8 steps (the same
8-step paths the w sweep used). 142/142 tests pass.
**31/31 claims pass** (claims 1–26 above unchanged and still
passing, reproduced byte-identically at the sigma = 0.05 row, which
is the v0.1.4 w = 8 configuration).

The analytic derivation, worked out from the code before measuring
(see PREREG.md): at the minimum, V = |tanh(x/2)| with x = log r ~
N(x0, s^2), s = sigma * sqrt(w/2) = 2 * sigma at w = 8, x0 =
log(0.8^1.5) = -0.3347 honeycomb, log(0.8) = -0.2231 square.
Deterministic Simpson quadrature gives E[V] / sd(V) per seed:
honeycomb 0.1657/0.0243, 0.1654/0.0485, 0.1681/0.0894,
0.2042/0.1386; square 0.1110/0.0247, 0.1113/0.0482, 0.1233/0.0805,
0.1779/0.1270 for sigma = 0.025 / 0.05 / 0.1 / 0.2. The fold
across x = 0 falsifies naive linear scaling: the quadrature sd
ratios are sd(0.2)/sd(0.05) = 2.86 / 2.63, sd(0.1)/sd(0.025) =
3.68 / 3.26, sd(0.2)/sd(0.025) = 5.70 / 5.14 (honeycomb / square),
and the predicted mean rises E[V](0.2) - E[V](0.025) are 0.0385 /
0.0669. The mean rise is REPORTED, not barred: the
paired-difference estimator's sd (~0.07) is larger than the
predicted rise, so barring it would make the claim a coin flip —
the same reasoning as v0.1.1's drop-based bars.

| Claim | Result |
|---|---|
| (27) sigma-honeycomb-visibility: minimum stays at dm = 3 at every sigma, V_min inside the per-sigma bands, return V(dm = 6) = 1 | **PASS** — curves dm 0..5: sigma = 0.025: 1.000, 0.866, 0.509, 0.165, 0.535, 0.877; sigma = 0.05: 1.000, 0.867, 0.509, 0.165, 0.535, 0.877; sigma = 0.1: 1.000, 0.867, 0.510, 0.164, 0.535, 0.877; sigma = 0.2: 1.000, 0.867, 0.513, 0.163, 0.537, 0.877. Argmin = 3 at every sigma; V_min = 0.1652 / 0.1647 / 0.1638 / 0.1628 (bands [0.08, 0.25] / [0.08, 0.25] / [0.04, 0.29] / [0.01, 0.40], nearest edge distance 0.0847); return V(dm = 6) = 1.0000 at every sigma (bar \|V − 1\| ≤ 1e-6). Mean rise V_min(0.2) − V_min(0.025) = −0.0024 (quadrature prediction +0.0385, reported, not barred) |
| (28) sigma-square-visibility: minimum stays at dm = 2 at every sigma, V_min inside the per-sigma bands, return V(dm = 4) = 1 | **PASS** — curves dm 0..4: sigma = 0.025: 1.000, 0.708, 0.111, 0.717, 1.000; sigma = 0.05: 1.000, 0.708, 0.110, 0.717, 1.000; sigma = 0.1: 1.000, 0.709, 0.109, 0.717, 1.000; sigma = 0.2: 1.000, 0.710, 0.108, 0.718, 1.000. Argmin = 2 at every sigma; V_min = 0.1105 / 0.1100 / 0.1091 / 0.1084 (bands [0.03, 0.20] / [0.03, 0.20] / [0.01, 0.24] / [0.00, 0.35], nearest edge distance 0.0800); return V(dm = 4) = 1.0000 at every sigma (bar \|V − 1\| ≤ 1e-6). Mean rise = −0.0021 (quadrature prediction +0.0669, reported, not barred) |
| (29) sigma-spread-scaling: the spread of V_min across seeds grows with sigma, following the predicted ratios | **PASS** — per-seed sd(V_min): honeycomb 0.0115 / 0.0228 / 0.0448 / 0.0869, square 0.0117 / 0.0231 / 0.0456 / 0.0884 for sigma = 0.025 / 0.05 / 0.1 / 0.2; ordering holds on both lattices. Ratios (both lattices): sd(0.2)/sd(0.05) = 3.82 (bar [1.8, 5.0], nearest edge distance 1.18), sd(0.1)/sd(0.025) = 3.91 (bar [2.2, 6.0]), sd(0.2)/sd(0.025) = 7.57 / 7.58 (bar [3.5, 10.0]). The ratios run ABOVE the quadrature ratios (2.86 / 3.68 / 5.70 honeycomb), because the frozen set's low-sigma sds ran low — see the post-run note below |
| (30) sigma-transmission: mean transmission stays centred on the analytic 0.5^8 at every sigma, turn-cost slope stays log(0.8) | **PASS** — T(sigma)/0.5^8 = 1.0215 / 1.0428 / 1.0850 / 1.1669 for sigma = 0.025 / 0.05 / 0.1 / 0.2 (bands [0.90, 1.10] / [0.81, 1.19] / [0.62, 1.38] / [0.24, 1.76], nearest edge distance 0.0785 at sigma = 0.025); turn-cost slopes −0.2231, R² = 1.0000 at every sigma, on both lattices (the square fits replicate the honeycomb fits exactly: same draws, same law). Disorder adds scatter, not drift — on the frozen seeds |
| (31) Separation: position stays put while spread grows and transmission stays centred | **PASS** — honeycomb argmins {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3}, square argmins {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2}; V_min depths and spreads and transmission ratios as in claims (27), (28), (29) and (30). This claim COMBINES claims (27), (28), (29) and (30); it is not an independent measurement, stated as such |

### Second-seed repeat (sigma headline sweeps, seeds {43, 8, 1235, 2027, 2719})

- sigma honeycomb visibility: **PASS** — V_min per sigma 0.1947 / 0.2228 / 0.2770 / 0.3767 (frozen-seed 0.1652 / 0.1647 / 0.1638 / 0.1628); argmins 3 at every sigma; rise +0.1820 (frozen-seed −0.0024).
- sigma square visibility: **PASS** — V_min per sigma 0.1405 / 0.1693 / 0.2249 / 0.3285 (frozen-seed 0.1105 / 0.1100 / 0.1091 / 0.1084); argmins 2 at every sigma; rise +0.1880 (frozen-seed −0.0021).
- sigma spread: **PASS** — per-seed sd: honeycomb 0.0167 / 0.0328 / 0.0629 / 0.1147, square 0.0170 / 0.0335 / 0.0647 / 0.1195; ordering holds on both lattices; ratios honeycomb 3.50 / 3.76 / 6.86, square 3.56 / 3.80 / 7.01, all inside the claim (29) bars.
- sigma transmission: **FAIL** — T(sigma)/0.5^8 = 1.0796 / 1.1646 / 1.3521 / 1.8080 for sigma = 0.025 / 0.05 / 0.1 / 0.2; the sigma = 0.2 ratio 1.8080 exceeds the frozen upper edge 1.76 by 0.0480 (the sigma = 0.1 ratio 1.3521 sits inside its [0.62, 1.38] band by only 0.0279, and sigma = 0.05 by 0.0254). The failure is driven by two tail seeds: seed 8's per-seed product is 3.3364 and seed 2719's is 2.4672 at sigma = 0.2. The 3-sigma normal-approximation band does not cover the skewed upper tail of the 5-seed product mean at sigma = 0.2 — the band was frozen before the run and stays put; the frozen claim (30) still passes, and the repeat failure is the honest record that the band's coverage is weaker than 3 sigma at the top end.
- Post-run note: the two seed sets straddle the truth, and the truth is where the quadrature says it is. A 100-seed check (seeds 1–100, run after the frozen evaluation to diagnose the contrast, not part of any claim) gives mean V_min per sigma: honeycomb 0.1652 / 0.1644 / 0.1656 / 0.2036 (rise +0.0384, quadrature +0.0385) and square 0.1105 / 0.1099 / 0.1209 / 0.1807 (rise +0.0702, quadrature +0.0669); per-seed sd(V): honeycomb 0.0260 / 0.0519 / 0.0979 / 0.1599 (quadrature 0.0243 / 0.0485 / 0.0894 / 0.1386) and square 0.0264 / 0.0527 / 0.0899 / 0.1490 (quadrature 0.0247 / 0.0482 / 0.0805 / 0.1270). So the quadrature derivation is right; the frozen 5 seeds drew a tight, low cluster (their per-seed sd is about half the true sd, a ~7% low draw) and the second 5 seeds drew a high one. The Jensen lift is real — the frozen mean just did not show it, and the second-seed mean overshot it. This answers the question the w sweep left open: the frozen-vs-second-seed contrast was luck, not law — five seeds are a noisy estimator of a near-cancellation's depth, and the pooled 10-seed means (honeycomb rise +0.0898, square +0.0929) sit between the two sets, above the quadrature value. V_min remains the least stable number in the package, reported, not hidden.

## Measured claims (v0.1.6) — the 20-seed sigma-depth run

Bars frozen in the PREREG.md addendum before the final run (pilot
seed 99). Same settings tau = 0.8, h = 0.5, w = 8, path length
8 steps (the same 8-step paths the sigma sweep used), but on 20
fresh frozen seeds 101–120 — unseen by every prior run: the
100-seed diagnostic saw 1–100, the frozen/second sets sit inside
1–100, and the pilot is seed 99. 158/158 tests pass.
**36/36 claims pass** (claims 1–31 above unchanged and still
passing, reproduced exactly at the sigma = 0.05 row, which is the
v0.1.4 w = 8 configuration).

The mean V_min rise is BARRED at last. The paired-difference
estimator over 20 seeds has sd 0.0270 honeycomb / 0.0254 square
(deterministic quadrature over z ~ N(0,1), E[D] = 0.0384 /
0.0669), so the rise bars [0.00, 0.10] honeycomb / [0.02, 0.12]
square are ~2 sigma wide around the quadrature predictions, not
coin flips. The transmission bands are NEW: exact-variance
3-sigma bands of the 20-seed product mean ([0.95, 1.05] / [0.90,
1.10] / [0.80, 1.20] / [0.59, 1.41], from sd =
sqrt((1+sigma²)^8 − 1)/sqrt(20) = 0.0158 / 0.0318 / 0.0644 /
0.1358, rounded outward), a new claim with a new band, never a
moved bar — claim (30)'s bands stay frozen and the v0.1.5 repeat
FAIL stays recorded.

| Claim | Result |
|---|---|
| (32) sigma20-honeycomb-lift: minimum stays at dm = 3 at every sigma, V_min inside the per-sigma bands, return V(dm = 6) = 1, mean rise inside [0.00, 0.10] | **PASS** — curves dm 0..5: sigma = 0.025: 1.000, 0.866, 0.509, 0.160, 0.534, 0.876; sigma = 0.05: 1.000, 0.867, 0.509, 0.155, 0.533, 0.876; sigma = 0.1: 1.000, 0.867, 0.512, 0.146, 0.533, 0.876; sigma = 0.2: 1.000, 0.871, 0.527, 0.168, 0.542, 0.878. Argmin = 3 at every sigma; V_min = 0.1603 / 0.1547 / 0.1458 / 0.1680 (bands [0.08, 0.25] / [0.08, 0.25] / [0.08, 0.25] / [0.11, 0.30], nearest edge distance 0.0580 at sigma = 0.2); return V(dm = 6) = 1.0000 at every sigma (bar \|V − 1\| ≤ 1e-6). Mean rise V_min(0.2) − V_min(0.025) = +0.0078 (bar [0.00, 0.10], quadrature prediction +0.0385, 1.1 sigma below prediction) — the lift is real but small on this seed set: V_min dips at sigma = 0.1 (0.1458) before rising at sigma = 0.2 (0.1680), and the bar is held by 0.0078, the closest call in the run |
| (33) sigma20-square-lift: minimum stays at dm = 2 at every sigma, V_min inside the per-sigma bands, return V(dm = 4) = 1, mean rise inside [0.02, 0.12] | **PASS** — curves dm 0..4: sigma = 0.025: 1.000, 0.708, 0.106, 0.716, 1.000; sigma = 0.05: 1.000, 0.709, 0.100, 0.716, 1.000; sigma = 0.1: 1.000, 0.711, 0.102, 0.717, 1.000; sigma = 0.2: 1.000, 0.719, 0.154, 0.724, 1.000. Argmin = 2 at every sigma; V_min = 0.1055 / 0.0999 / 0.1024 / 0.1536 (bands [0.03, 0.20] / [0.03, 0.20] / [0.04, 0.21] / [0.09, 0.27], nearest edge distance 0.0624 at sigma = 0.1); return V(dm = 4) = 1.0000 at every sigma (bar \|V − 1\| ≤ 1e-6). Mean rise = +0.0481 (bar [0.02, 0.12], quadrature prediction +0.0669, 0.7 sigma below prediction) |
| (34) sigma20-spread-scaling: the spread of V_min across seeds grows with sigma, following the predicted ratios under tighter bars | **PASS** — per-seed sd(V_min): honeycomb 0.0243 / 0.0482 / 0.0911 / 0.1451, square 0.0247 / 0.0490 / 0.0814 / 0.1286 for sigma = 0.025 / 0.05 / 0.1 / 0.2; ordering holds on both lattices. The sds land almost exactly on the quadrature values (honeycomb 0.0243 / 0.0485 / 0.0894 / 0.1386, square 0.0247 / 0.0482 / 0.0805 / 0.1270), where the 5-seed frozen set ran at half the true sd. Ratios: honeycomb 3.01 / 3.75 / 5.97, square 2.63 / 3.30 / 5.22 (bars [2.0, 4.0] / [2.6, 5.0] / [4.0, 8.0], nearest edge distance 0.63, square sd(0.2)/sd(0.05) = 2.63) |
| (35) sigma20-transmission: mean transmission stays centred on the analytic 0.5^8 at every sigma inside the NEW exact-variance bands, turn-cost slope stays log(0.8) | **PASS** — T(sigma)/0.5^8 = 1.0003 / 0.9997 / 0.9963 / 0.9832 for sigma = 0.025 / 0.05 / 0.1 / 0.2 (bands [0.95, 1.05] / [0.90, 1.10] / [0.80, 1.20] / [0.59, 1.41], nearest edge distance 0.0497 at sigma = 0.025); turn-cost slopes −0.2231, R² = 1.0000 at every sigma, on both lattices (the square fits replicate the honeycomb fits exactly: same draws, same law). Disorder adds scatter, not drift — on 20 seeds the mean sits almost exactly on the analytic value at every sigma, where the 5-seed frozen mean ran 1.02–1.17 |
| (36) Separation: the lift is real, the position still stays put | **PASS** — honeycomb argmins {0.025: 3, 0.05: 3, 0.1: 3, 0.2: 3}, square argmins {0.025: 2, 0.05: 2, 0.1: 2, 0.2: 2}; mean rises honeycomb +0.0078, square +0.0481; V_min depths and spreads and transmission ratios as in claims (32), (33), (34) and (35). This claim COMBINES claims (32), (33), (34) and (35); it is not an independent measurement, stated as such |

### 20-seed repeat (sigma headline sweeps, seeds 121–140)

- sigma20 honeycomb lift: **PASS** — V_min per sigma 0.1627 / 0.1594 / 0.1551 / 0.2048 (frozen-seed 0.1603 / 0.1547 / 0.1458 / 0.1680); argmins 3 at every sigma; rise +0.0422 (frozen-seed +0.0078, quadrature +0.0385 — within 0.0037, closer than the frozen set).
- sigma20 square lift: **PASS** — V_min per sigma 0.1079 / 0.1047 / 0.1160 / 0.1866 (frozen-seed 0.1055 / 0.0999 / 0.1024 / 0.1536); argmins 2 at every sigma; rise +0.0787 (frozen-seed +0.0481, quadrature +0.0669 — within 0.0118).
- sigma20 spread: **PASS** — per-seed sd: honeycomb 0.0239 / 0.0480 / 0.0924 / 0.1223, square 0.0243 / 0.0487 / 0.0749 / 0.1041; ordering holds on both lattices; ratios honeycomb 2.55 / 3.87 / 5.11, square 2.14 / 3.08 / 4.29, all inside the claim (34) bars (nearest edge distance 0.14, square sd(0.2)/sd(0.05) = 2.14 vs the 2.0 lower edge).
- sigma20 transmission: **PASS** — T(sigma)/0.5^8 = 0.9953 / 0.9904 / 0.9800 / 0.9560 for sigma = 0.025 / 0.05 / 0.1 / 0.2, all inside the claim (35) bands — including sigma = 0.2, where the 5-seed repeat FAILED at 1.8080 against the frozen edge 1.76.
- Post-run note: the two 20-seed sets bracket the quadrature prediction far more tightly than the two 5-seed sets did. The pooled 40-seed rises (honeycomb +0.0250, square +0.0634) sit close to the quadrature values (+0.0385 / +0.0669); the pooled 10-seed rises from v0.1.5 (+0.0898 / +0.0929) both overshot them. The frozen set's honeycomb rise (+0.0078) is the low draw this time and the repeat set's (+0.0422) the high one — the same luck-of-the-draw pattern as v0.1.5, now at a quarter of the noise. V_min remains the least stable number in the package, reported, not hidden.

## The reading in one sentence (v0.1.6)

**The lift is real, and the position still stays put: on 20 fresh
seeds the mean V_min rises with sigma — honeycomb +0.0078, square
+0.0481, both inside their preregistered bars — while the minimum
stays at dm = 3 on the honeycomb and dm = 2 on the square at every
sigma, the per-seed spread lands almost exactly on the quadrature
values (sd 0.024 to 0.145 honeycomb, 0.025 to 0.129 square), and
transmission sits almost exactly on the analytic 0.5^8 (1.0003 to
0.9832) — so twenty seeds are enough to see the Jensen lift the
five-seed frozen mean could not show, and the repeat set confirms
it (rises +0.0422 / +0.0787, both closer to the quadrature
predictions than the frozen set); the disorder strength still
separates cleanly from the interference — it moves the spread and
the mean depth, never the position.**

## The reading in one sentence (v0.1.5)

**The minimum stayed put AND its depth stayed flat on the frozen
seeds: at every sigma the minimum is at dm = 3 on the honeycomb
and dm = 2 on the square, with V_min 0.165 to 0.163 (honeycomb) and
0.111 to 0.108 (square) as sigma runs from 0.025 to 0.2, while the
per-seed SPREAD grows with sigma exactly as the analytic scaling
predicts (sd 0.012 to 0.087 honeycomb, 0.012 to 0.088 square) and
transmission stays centred on the analytic 0.5^8 — so the disorder
strength separates cleanly from the interference: it moves the
spread, not the position, and not the mean depth; and the
second-seed repeat, where V_min rises steeply with sigma, is the
same law seen from the other side of a five-seed draw — the lift
is real (a 100-seed check puts it at the quadrature value), five
seeds are just a noisy estimator of it.**

## The reading in one sentence (v0.1.4)

**The minimum stayed put AND its depth stayed put on the frozen
seeds: at every w the minimum is at dm = 3 on the honeycomb and
dm = 2 on the square, with V_min spread 0.010 across w on both
lattices, while absolute transmission falls as 0.5^w — so the
barrier width separates cleanly from the interference; and the
second-seed repeat shows V_min rising with w (spread 0.057), the
disorder growth the analytic derivation predicts: the barrier cuts
the magnitude, not the geometry, and only the disorder count
moves the depth.**

## The reading in one sentence (v0.1.3)

**The minimum stayed put AND its depth stayed put: at every h the
minimum is at dm = 3 on the honeycomb and dm = 2 on the square,
with V_min spread 0.014 across h on both lattices (position and
depth are set by phase and magnitude-ratio, neither of which h
touches), while absolute transmission falls as (1 − h)^6 — so the
barrier height separates cleanly from the interference: the
barrier cuts the magnitude, not the geometry.**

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
make test    # 158 tests, stdlib unittest
make run     # full claim table, with the second-seed repeat
```

Requires Python ≥ 3.10. Stdlib only — no NumPy, no network.

## Files

- `bee_superposition_microtubule/honeycomb.py` — the hexagonal lattice (cells, neighbours, vertex patch, Hales perimeters) and the paths through it (straight, zigzag, fixed-turn-count).
- `bee_superposition_microtubule/square.py` — the square lattice (v0.1.1): 4 neighbours at 90-degree steps, checkerboard patch, same path shapes; the discriminating geometry test.
- `bee_superposition_microtubule/superposition.py` — the per-link transmission law, complex amplitudes, visibility, phase noise, parallel paths. Takes a `lattice` parameter (honeycomb by default); the phase per turn is the lattice's own (pi/3 honeycomb, pi/2 square). Since v0.1.2 it also takes a `tau` parameter (default 0.8, the turn-cost factor); the v0.1.2 sweep runs tau in {0.6, 0.8, 0.95} on both lattices. Since v0.1.5 it also takes a `disorder_sigma` parameter (default 0.05, the per-link disorder strength); the v0.1.5 sweep runs sigma in {0.025, 0.05, 0.1, 0.2} on both lattices.
- `bee_superposition_microtubule/microtubule.py` — the 13-protofilament cylinder mapping: axial and helical paths, dimer advances, seam crossings.
- `bee_superposition_microtubule/lab.py` — the measured claims (1)–(7), (8)–(13), (14)–(18), (19)–(22), (23)–(26), (27)–(31) and (32)–(36), and the second-seed and 20-seed repeats.
- `PREREG.md` — the preregistration: claims, bars, pilot seed, directions, written before each final run (v0.1.1, v0.1.2, v0.1.3, v0.1.4, v0.1.5 and v0.1.6 addenda included).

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
- The h sweep (v0.1.3) is a geometry test of the toy: it separates
  the barrier height (absolute transmission, falling as (1 - h)^6)
  from the interference (position and depth of the visibility
  minimum, both h-invariant). No h result is a microtubule claim,
  and no h value is a physical constant of any real system. At
  h = 0 the T clamp (T in [0, 1]) binds on the straight path and
  pulls V_min and the turn-cost slope slightly below their
  no-clamp values (frozen-seed honeycomb V_min 0.1500 vs analytic
  0.1658; slope -0.2150 vs log(0.8) = -0.2231); h = 1 is excluded
  from the sweep because it is degenerate (T = 0, V = 0 by the
  all-zero rule), not an interference measurement.
- The w sweep (v0.1.4) is a geometry test of the toy: it separates
  the barrier width (absolute transmission, falling as 0.5^w, and
  the disorder count per path) from the interference (position and
  depth of the visibility minimum, with no systematic w-dependence
  on the frozen seeds). No w result is a microtubule claim, and no
  w value is a physical constant of any real system. The depth is
  the least stable number in the package: on the second-seed
  repeat V_min rises monotonically with w (honeycomb 0.1658 →
  0.2228, square 0.1111 → 0.1693), the disorder growth the analytic
  derivation predicts (per-seed sd 0.0172 × √w, Jensen lift on a
  near-cancellation) — reported, not hidden.
- The sigma sweep (v0.1.5) is a geometry test of the toy: it
  separates the disorder strength (the per-seed spread of the
  visibility depth, growing with sigma as the analytic scaling
  predicts) from the interference (position and mean depth of the
  visibility minimum, both sigma-invariant on the frozen seeds).
  No sigma result is a microtubule claim, and no sigma value is a
  physical constant of any real system. The depth is the least
  stable number in the package: the frozen-seed mean V_min is
  flat across sigma (rises -0.0024 honeycomb, -0.0021 square)
  while the second-seed mean rises steeply (+0.1820 / +0.1880) —
  a 100-seed check puts the true rise at the quadrature value
  (+0.0384 / +0.0702), so the two 5-seed sets straddle the truth
  and the frozen-vs-second contrast is luck, not law — reported,
  not hidden. The second-seed transmission repeat FAILS at sigma =
  0.2 (ratio 1.8080 against the frozen upper edge 1.76): the
  3-sigma normal-approximation band does not cover the skewed
  upper tail of the 5-seed product mean there — the frozen claim
  (30) still passes, and the repeat failure is kept visible.
- The 20-seed sigma-depth run (v0.1.6) is a geometry test of the
  toy: it bars the mean V_min rise the 5-seed frozen mean could
  not show, on 20 fresh seeds (101-120) unseen by every prior
  run, with a 20-seed repeat (121-140). No v0.1.6 result is a
  microtubule claim, and no sigma value is a physical constant of
  any real system. The depth is the least stable number in the
  package: the frozen set's honeycomb rise (+0.0078) holds its
  bar by only 0.0078, while the repeat set's (+0.0422) lands
  almost on the quadrature prediction (+0.0385) — the same
  luck-of-the-draw pattern as v0.1.5, now at a quarter of the
  noise; the pooled 40-seed rises (+0.0250 honeycomb, +0.0634
  square) sit close to the quadrature values (+0.0385 /
  +0.0669) — reported, not hidden. The claim (35) transmission
  bands are a NEW claim with NEW bands, not a widening of claim
  (30): claim (30)'s bands stay frozen and the v0.1.5 repeat
  FAIL stays recorded.
- Brisson sole author. No partner, funding, or endorsement exists.
