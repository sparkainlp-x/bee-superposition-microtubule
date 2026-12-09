# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
# Changelog

## 0.1.6 (2026-12-07)

The 20-seed sigma-depth run: the same sigma sweep (sigma in
{0.025, 0.05, 0.1, 0.2} at fixed w = 8, h = 0.5, tau = 0.8 on
BOTH lattices, on the same 8-step paths) on 20 fresh frozen seeds
101-120, unseen by every prior run -- the 100-seed diagnostic saw
1-100, the frozen/second sets sit inside 1-100, and the pilot is
seed 99. The v0.1.5 diagnosis is converted into claims, with the
mean V_min rise BARRED at last: the paired-difference estimator
over 20 seeds has sd 0.0270 honeycomb / 0.0254 square (deterministic
quadrature over z ~ N(0,1), E[D] = 0.0384 / 0.0669), so the rise
bars [0.00, 0.10] honeycomb / [0.02, 0.12] square are ~2 sigma
wide around the quadrature predictions, not coin flips. The
transmission bands are NEW (exact-variance 3-sigma bands of the
20-seed product mean: [0.95, 1.05] / [0.90, 1.10] / [0.80, 1.20] /
[0.59, 1.41], from sd = sqrt((1+sigma^2)^8 - 1)/sqrt(20)), a new
claim with a new band, never a moved bar: claim (30)'s bands stay
frozen and the v0.1.5 repeat FAIL (1.8080 vs 1.76) stays recorded.
Measured claims (bars frozen in the PREREG.md v0.1.6 addendum
before the run, pilot seed 99): 36/36 pass, 158/158 tests pass.
Claims (1)-(31) unchanged and still passing, reproduced exactly
at the sigma = 0.05 row (the v0.1.4 w = 8 configuration).

- `lab.py` extended with claims (32)-(36) and
  `repeat_20seeds()`; new `tests/test_sigma20_sweep.py`;
  `test_lab.py` updated to 36 claims.
- (32) sigma20-honeycomb-lift PASS: argmin = 3 at every sigma;
  V_min = 0.1603 / 0.1547 / 0.1458 / 0.1680 for sigma = 0.025 /
  0.05 / 0.1 / 0.2 (bands [0.08, 0.25] / [0.08, 0.25] /
  [0.08, 0.25] / [0.11, 0.30], nearest edge distance 0.0580 at
  sigma = 0.2); return V(dm = 6) = 1.0000 at every sigma (bar
  |V - 1| <= 1e-6). Mean rise V_min(0.2) - V_min(0.025) =
  +0.0078 (bar [0.00, 0.10], quadrature prediction +0.0385,
  1.1 sigma below prediction) -- the lift is real but small on
  this seed set: V_min dips at sigma = 0.1 (0.1458) before
  rising at sigma = 0.2 (0.1680), and the bar is held by 0.0078,
  the closest call in the run. The 20-seed mean at sigma = 0.2
  (0.1680) still sits 0.0362 below the quadrature E[V]
  (0.2042); the estimator's sd (0.0270) is still comparable to
  the rise, so a single 20-seed set can land anywhere in the
  bar -- the repeat set is the check.
- (33) sigma20-square-lift PASS: argmin = 2 at every sigma;
  V_min = 0.1055 / 0.0999 / 0.1024 / 0.1536 (bands [0.03, 0.20]
  / [0.03, 0.20] / [0.04, 0.21] / [0.09, 0.27], nearest edge
  distance 0.0624 at sigma = 0.1); return V(dm = 4) = 1.0000 at
  every sigma. Mean rise = +0.0481 (bar [0.02, 0.12],
  quadrature prediction +0.0669, 0.7 sigma below prediction).
- (34) sigma20-spread-scaling PASS: per-seed sd(V_min)
  honeycomb 0.0243 / 0.0482 / 0.0911 / 0.1451, square 0.0247 /
  0.0490 / 0.0814 / 0.1286 -- almost exactly the quadrature
  values (honeycomb 0.0243 / 0.0485 / 0.0894 / 0.1386, square
  0.0247 / 0.0482 / 0.0805 / 0.1270), where the 5-seed frozen
  set ran at half the true sd. Ratios: honeycomb 3.01 / 3.75 /
  5.97, square 2.63 / 3.30 / 5.22 (bars [2.0, 4.0] / [2.6,
  5.0] / [4.0, 8.0], nearest edge distance 0.63, square
  sd(0.2)/sd(0.05) = 2.63). The tighter bars hold on both
  lattices.
- (35) sigma20-transmission PASS: T(sigma)/0.5^8 = 1.0003 /
  0.9997 / 0.9963 / 0.9832 (bands [0.95, 1.05] / [0.90, 1.10] /
  [0.80, 1.20] / [0.59, 1.41], nearest edge distance 0.0497 at
  sigma = 0.025); turn-cost slopes -0.2231, R^2 = 1.0000 at
  every sigma, on both lattices. Disorder adds scatter, not
  drift -- on 20 seeds the mean sits almost exactly on the
  analytic value at every sigma, where the 5-seed frozen mean
  ran 1.02-1.17.
- (36) sigma20-separation PASS: the lift is real, the position
  still stays put. Combines claims (32), (33), (34) and (35);
  not independent.
- 20-seed repeat (seeds 121-140): all four headline checks
  PASS. Honeycomb V_min 0.1627 / 0.1594 / 0.1551 / 0.2048, rise
  +0.0422 (quadrature +0.0385 -- within 0.0037, closer than the
  frozen set's +0.0078); square V_min 0.1079 / 0.1047 / 0.1160 /
  0.1866, rise +0.0787 (quadrature +0.0669, within 0.0118).
  Spread ratios honeycomb 2.55 / 3.87 / 5.11, square 2.14 /
  3.08 / 4.29 (nearest edge distance 0.14, square
  sd(0.2)/sd(0.05) = 2.14 vs the 2.0 lower edge). Transmission
  0.9953 / 0.9904 / 0.9800 / 0.9560, all inside the claim (35)
  bands -- including sigma = 0.2, where the 5-seed repeat
  FAILED at 1.8080. The pooled 40-seed rises (honeycomb
  +0.0250, square +0.0634) sit close to the quadrature values
  (+0.0385 / +0.0669): the two 20-seed sets bracket the
  quadrature prediction far more tightly than the two 5-seed
  sets did (pooled 10-seed rises +0.0898 / +0.0929, both
  overshooting). V_min remains the least stable number in the
  package, reported, not hidden.

## 0.1.5 (2026-12-07)

The disorder-strength (sigma) sweep: sigma in {0.025, 0.05, 0.1,
0.2} at fixed w = 8, h = 0.5, tau = 0.8 on BOTH lattices, on the
same 8-step paths the w sweep used, isolating the
sigma-dependence the w sweep could only hint at (the w sweep
showed disorder growth exists: frozen-seed V_min spread 0.010
across w, second-seed spread 0.057 with V_min rising with w).
The analytic derivation, worked out from the code before
measuring: at the minimum V = |tanh(x/2)| with x = log r ~
N(x0, s^2), s = sigma * sqrt(w/2) = 2 * sigma at w = 8, x0 =
log(0.8^1.5) = -0.3347 honeycomb, log(0.8) = -0.2231 square;
deterministic Simpson quadrature gives E[V] / sd(V) per seed
0.1657/0.0243, 0.1654/0.0485, 0.1681/0.0894, 0.2042/0.1386
(honeycomb) and 0.1110/0.0247, 0.1113/0.0482, 0.1233/0.0805,
0.1779/0.1270 (square); the fold across x = 0 falsifies naive
linear scaling (quadrature sd ratios 2.86 / 3.68 / 5.70
honeycomb, 2.63 / 3.26 / 5.14 square) and the predicted mean
rises E[V](0.2) - E[V](0.025) are 0.0385 / 0.0669. The mean rise
is REPORTED, not barred: the paired-difference estimator's sd
(~0.07) is larger than the predicted rise, so barring it would
make the claim a coin flip. Measured claims (bars frozen in the
PREREG.md v0.1.5 addendum before the final run, pilot seed 99,
frozen seeds {42, 7, 1234, 2026, 2718}): 31/31 pass, 142/142
tests pass. Claims (1)–(26) unchanged and still passing,
reproduced byte-identically at the sigma = 0.05 row (the v0.1.4
w = 8 configuration).

- `superposition.py` generalised with a `disorder_sigma`
  parameter (default 0.05; `transmission`, `amplitude`,
  `superpose`); `lab.py` extended with claims (27)–(31); new
  `tests/test_sigma_sweep.py`; `test_lab.py` updated to 31
  claims.
- (27) sigma-honeycomb-visibility PASS: argmin = 3 at every
  sigma; V_min = 0.1652 / 0.1647 / 0.1638 / 0.1628 for sigma =
  0.025 / 0.05 / 0.1 / 0.2 (bands [0.08, 0.25] / [0.08, 0.25] /
  [0.04, 0.29] / [0.01, 0.40], nearest edge distance 0.0847);
  return V(dm = 6) = 1.0000 at every sigma. Mean rise
  V_min(0.2) - V_min(0.025) = -0.0024 (quadrature prediction
  +0.0385, reported, not barred).
- (28) sigma-square-visibility PASS: argmin = 2 at every sigma;
  V_min = 0.1105 / 0.1100 / 0.1091 / 0.1084 (bands [0.03, 0.20]
  / [0.03, 0.20] / [0.01, 0.24] / [0.00, 0.35], nearest edge
  distance 0.0800); return V(dm = 4) = 1.0000 at every sigma.
  Mean rise = -0.0021 (quadrature prediction +0.0669, reported,
  not barred).
- (29) sigma-spread-scaling PASS: per-seed sd(V_min) honeycomb
  0.0115 / 0.0228 / 0.0448 / 0.0869, square 0.0117 / 0.0231 /
  0.0456 / 0.0884; ordering holds on both lattices; ratios
  sd(0.2)/sd(0.05) = 3.82 (bar [1.8, 5.0], nearest edge distance
  1.18), sd(0.1)/sd(0.025) = 3.91 (bar [2.2, 6.0]),
  sd(0.2)/sd(0.025) = 7.57 / 7.58 (bar [3.5, 10.0]). The ratios
  run ABOVE the quadrature ratios (2.86 / 3.68 / 5.70
  honeycomb), because the frozen set's low-sigma sds ran low.
- (30) sigma-transmission PASS: T(sigma)/0.5^8 = 1.0215 /
  1.0428 / 1.0850 / 1.1669 (bands [0.90, 1.10] / [0.81, 1.19] /
  [0.62, 1.38] / [0.24, 1.76], nearest edge distance 0.0785 at
  sigma = 0.025); turn-cost slopes -0.2231, R^2 = 1.0000 at
  every sigma, on both lattices (the square fits replicate the
  honeycomb fits exactly: same draws, same law).
- (31) sigma-separation PASS: position stays put (honeycomb
  argmins 3, square argmins 2, at every sigma) while spread
  grows and transmission stays centred. THE DISORDER STRENGTH
  SEPARATES CLEANLY FROM THE INTERFERENCE: it moves the spread,
  not the position, and not the mean depth. Combination of
  claims (27), (28), (29) and (30), not an independent
  measurement.
- Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}): sigma
  honeycomb V_min 0.1947 / 0.2228 / 0.2770 / 0.3767 (rise
  +0.1820), sigma square V_min 0.1405 / 0.1693 / 0.2249 / 0.3285
  (rise +0.1880); argmins stay put at every sigma; sigma spread
  ratios honeycomb 3.50 / 3.76 / 6.86, square 3.56 / 3.80 /
  7.01, all inside the claim (29) bars; sigma transmission
  ratios 1.0796 / 1.1646 / 1.3521 / 1.8080 -- the sigma = 0.2
  ratio 1.8080 EXCEEDS the frozen upper edge 1.76 by 0.0480, so
  the sigma transmission repeat FAILS (driven by seed 8's
  per-seed product 3.3364 and seed 2719's 2.4672). The 3-sigma
  normal-approximation band does not cover the skewed upper
  tail of the 5-seed product mean at sigma = 0.2; the band was
  frozen before the run and stays put, the frozen claim (30)
  still passes, and the repeat failure is kept visible. NOTE the
  contrast, reported not hidden: the frozen-seed mean V_min is
  flat across sigma while the second-seed mean rises steeply. A
  100-seed check (seeds 1-100, run after the frozen evaluation
  to diagnose the contrast, not part of any claim) pins the true
  mean V_min at the quadrature value -- honeycomb rise +0.0384
  (quadrature +0.0385), square rise +0.0702 (quadrature
  +0.0669); per-seed sd(V) honeycomb 0.0260 / 0.0519 / 0.0979 /
  0.1599 (quadrature 0.0243 / 0.0485 / 0.0894 / 0.1386), square
  0.0264 / 0.0527 / 0.0899 / 0.1490 (quadrature 0.0247 / 0.0482 /
  0.0805 / 0.1270). The quadrature derivation is right; the
  frozen 5 seeds drew a tight, low cluster (per-seed sd about
  half the true sd) and the second 5 seeds drew a high one. The
  Jensen lift is real; the frozen mean did not show it and the
  second-seed mean overshot it. The frozen-vs-second-seed
  contrast the w sweep left open was luck, not law: five seeds
  are a noisy estimator of a near-cancellation's depth.
- No bar was moved after the final run; no threshold was changed.

## 0.1.4 (2026-12-07)

The barrier-width (w) sweep: w in {0, 2, 4, 6, 8} at h = 0.5 on BOTH
lattices, separating the barrier width from the interference -- and,
unlike the h sweep, genuinely testing cancellation vs disorder
growth (the h sweep's disorder count was fixed at 6). The analytic
prediction, worked out from the code before measuring: the
(1 - h)^w factor is common to both interfering paths (same barrier
block on either lattice) so it cancels exactly in the visibility
ratio -- V_min is w-invariant in the no-disorder limit, while
absolute transmission falls as 0.5^w. With disorder, V_min moves
with w at the scale sd(V) = 0.0172 * sqrt(w) per seed (0.049 at
w = 8), so the frozen-seed mean spread was expected near ~0.05.
The sweep runs on 8-step paths so every w is a real block of w
links (barrier_links clamps w to the edge count: w = 8 on 6-step
paths would be identical to w = 6, and on 7-step paths it would
clamp to 7). Measured claims (bars frozen in the PREREG.md v0.1.4
addendum before the final run, pilot seed 99, frozen seeds {42, 7,
1234, 2026, 2718}): 26/26 pass, 124/124 tests pass. Claims (1)–(22)
unchanged and still passing, reproduced exactly at the w = 6 row.

- `lab.py` generalised with a `width` parameter (default 6;
  `_mean_transmission`, `_mean_visibility`, `claim_turn_cost`,
  `claim_square_turn_cost`, `_visibility_curve`,
  `_square_visibility_curve`, `_honeycomb_return_dm6`) and a
  `steps` parameter for the path length, and extended with claims
  (23)–(26); new `tests/test_w_sweep.py`; `test_lab.py` updated to
  26 claims.
- (23) w-honeycomb-visibility PASS: argmin = 3 at every w; V_min =
  0.1658 / 0.1736 / 0.1739 / 0.1639 / 0.1647 for w = 0 / 2 / 4 / 6 /
  8 (analytic 0.1658, band [0.08, 0.28], nearest edge distance
  0.0839); spread across w = 0.0100 (bar <= 0.10, distance 0.0900);
  return V(dm = 6) = 1.0000 at every w. The w = 0 value is the
  analytic value exactly (no disorder draws at w = 0); the w = 6
  row reproduces the v0.1.3 numbers exactly.
- (24) w-square-visibility PASS: argmin = 2 at every w; V_min =
  0.1111 / 0.1191 / 0.1194 / 0.1093 / 0.1100 (analytic 0.1111, band
  [0.03, 0.22], nearest edge distance 0.0793); spread across w =
  0.0101 (bar <= 0.10, distance 0.0899); return V(dm = 4) = 1.0000
  at every w.
- (25) w-transmission-scaling PASS: T(straight, w = 0) = 1.0000
  exactly; T(w)/T(0) = 0.258728 / 0.064864 / 0.016150 / 0.004074
  for w = 2 / 4 / 6 / 8 (analytic 0.25 / 0.0625 / 0.015625 /
  0.00390625, relative 1.0349 / 1.0378 / 1.0336 / 1.0428, inside
  the [0.80, 1.25] bar, nearest edge distance 0.2072); turn-cost
  slopes -0.2231, R^2 = 1.0000 at every w, on both lattices (the
  square fits replicate the honeycomb fits exactly: same draws,
  same law).
- (26) w-separation PASS: position stays put (honeycomb argmins 3,
  square argmins 2, at every w) AND depth stays put (V_min spreads
  0.0100 / 0.0101) while transmission falls by 0.5^w. THE BARRIER
  WIDTH SEPARATES CLEANLY FROM THE INTERFERENCE: the barrier cuts
  the magnitude, not the geometry. Combination of claims (23),
  (24) and (25), not an independent measurement.
- Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}): w honeycomb
  V_min 0.1658 / 0.1663 / 0.1835 / 0.2034 / 0.2228 (spread 0.0570),
  w square V_min 0.1111 / 0.1116 / 0.1292 / 0.1494 / 0.1693 (spread
  0.0582); argmins stay put at every w; w transmission ratios
  0.264776 / 0.070006 / 0.017857 / 0.004549 (relative 1.0591 /
  1.1201 / 1.1429 / 1.1646, inside the [0.80, 1.25] bar, nearest
  edge distance 0.0854, the closest call in the repeat). NOTE the
  contrast, reported not hidden: on the frozen seeds V_min barely
  moves with w (spread 0.010), while on the second seeds it rises
  monotonically with w (spread 0.057) -- exactly the disorder
  growth the analytic derivation predicts (per-seed sd 0.0172 *
  sqrt(w), Jensen lift on a near-cancellation). The w = 6
  second-seed values (0.2034 / 0.1494) are the same values the h
  sweep's second-seed repeat reported, as they must be: w = 6,
  h = 0.5 is the same configuration. Both seed sets pass every
  bar.
- No bar was moved after the final run; no threshold was changed.

## 0.1.3 (2026-12-07)

The barrier-height (h) sweep: h in {0.0, 0.25, 0.5, 0.75} on BOTH
lattices, separating the barrier height from the interference. The
analytic prediction, worked out from the code before measuring: the
(1 - h)^w factor is common to both interfering paths (same barrier
block, w = 6, on either lattice) so it cancels exactly in the
visibility ratio -- V_min is h-invariant, while absolute
transmission falls as (1 - h)^6. Measured claims (bars frozen in
the PREREG.md v0.1.3 addendum before the final run, pilot seed 99,
frozen seeds {42, 7, 1234, 2026, 2718}): 22/22 pass, 111/111 tests
pass. Claims (1)–(18) unchanged and still passing, reproduced
exactly at the h = 0.5 row.

- `lab.py` generalised with a `height` parameter (default 0.5;
  `_mean_transmission`, `_mean_visibility`, `claim_turn_cost`,
  `claim_square_turn_cost`, `_visibility_curve`,
  `_square_visibility_curve`, `_honeycomb_return_dm6`) and extended
  with claims (19)–(22); new `tests/test_h_sweep.py`; `test_lab.py`
  updated to 22 claims.
- (19) h-honeycomb-visibility PASS: argmin = 3 at every h; V_min =
  0.1500 / 0.1639 / 0.1639 / 0.1639 for h = 0.0 / 0.25 / 0.5 / 0.75
  (analytic 0.1658, band [0.08, 0.28]); spread across h = 0.0139
  (bar <= 0.10, distance 0.0861); return V(dm = 6) = 1.0000 at
  every h. The h = 0 value sits BELOW the analytic value, as the
  preregistration predicted from the T clamp (straight-path T is
  clipped at 1 on ~half the draws at h = 0); the h = 0.25 / 0.5 /
  0.75 curves are identical to each other, as the exact
  cancellation predicts.
- (20) h-square-visibility PASS: argmin = 2 at every h; V_min =
  0.0952 / 0.1093 / 0.1093 / 0.1093 (analytic 0.1111, band [0.03,
  0.22]); spread across h = 0.0141 (bar <= 0.10, distance 0.0859);
  return V(dm = 4) = 1.0000 at every h.
- (21) h-transmission-scaling PASS: T(straight, h = 0) = 0.9721;
  T(h)/T(0) = 0.189231 / 0.016613 / 0.000260 for h = 0.25 / 0.5 /
  0.75 (analytic 0.177979 / 0.015625 / 0.000244, relative 1.0632
  each -- the h = 0 clamp lifts every ratio by 6.3%, inside the
  [0.85, 1.20] bar, distance 0.1368); turn-cost slopes -0.2150 at
  h = 0 (expected -0.2231, R^2 = 0.9981 -- the clamp again, the
  closest frozen call, distance 0.0419 to the 0.05 bar) and
  -0.2231, R^2 = 1.0000 at h = 0.25 / 0.5 / 0.75, on both lattices
  (the square fits replicate the honeycomb fits exactly: same
  draws, same law).
- (22) h-separation PASS: position stays put (honeycomb argmins 3,
  square argmins 2, at every h) AND depth stays put (V_min spreads
  0.0139 / 0.0141) while transmission falls by (1 - h)^6. THE
  BARRIER HEIGHT SEPARATES CLEANLY FROM THE INTERFERENCE: the
  barrier cuts the magnitude, not the geometry. Combination of
  claims (19), (20) and (21), not an independent measurement.
- Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}): h honeycomb
  V_min 0.1723 / 0.2034 / 0.2034 / 0.2034 (spread 0.0311), h square
  V_min 0.1177 / 0.1494 / 0.1494 / 0.1494 (spread 0.0317); argmins
  stay put at every h; h transmission ratios 0.203407 / 0.017857 /
  0.000279 (relative 1.1429 each -- the h = 0 clamp lift is larger
  on these seeds, 14.3%, still inside the [0.85, 1.20] bar,
  distance 0.0571, the closest call in the repeat; reported, not
  hidden).
- No bar was moved after the final run; no threshold was changed.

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
