# Copyright (c) 2026 Jean-Francois Brisson (Spark AI NLP)
# SPDX-License-Identifier: AGPL-3.0-only
"""The laboratory: the pipeline and the measured claims.

Pipeline: honeycomb -> path -> amplitude -> superposition -> measure.

The per-link law is reused exactly from bee-geometry-tunneling
v0.1.0: T = tau^m * (1 - h)^w * prod(1 + eps_i), tau = 0.8 per
60-degree turn, eps ~ N(0, 0.05) per link, drawn from stdlib
random.Random (so the jitter realisations differ from the earlier
package's draws; the law is the same).

Claims, bars frozen before evaluation (see PREREG.md; the pilot
seed was 99 and was used only to check directions, never to set a
bar after seeing a final result):

(1) Geometry: each cell has 6 neighbours at 60-degree steps, distance
    sqrt(3); interior angle 120 degrees; the 7-cell vertex patch is
    bipartite (24 vertices, 30 edges, 12/12); Hales order holds
    (hexagon < square < triangle perimeter for unit area). Exact.
(2) Turn cost: at fixed barrier width and height, log transmission is
    linear in the number of 60-degree turns with slope = log(0.8)
    within 0.05, R^2 >= 0.90 (mean over seeds).
(3) Superposition visibility: V(straight + straight) exceeds
    V(straight + zigzag) by at least 0.05, and V falls strictly as
    the turn-count difference grows from 0 to 3 turns (phase
    difference 0 to pi). The full curve to 5 turns is reported: V
    rises again at 4-5 turns because the phase wraps past pi -- a
    measured property of this toy, not a claim.
(4) Decoherence: mean V falls strictly as phase-noise sigma grows
    over (0, 0.1, 0.3, 0.5, 1.0), and V(sigma = 0.5) <= 0.85.
    Noise model: each link of a path adds delta ~ N(0, sigma)
    radians; a path's phase noise is the sum over its 6 links; the
    two paths' noises are independent. 400 draws per frozen seed.
(5) Microtubule mapping: axial-path transmission is at least 2x
    helical-path transmission through the same barrier, and the
    helical visibility (axial + helical superposition) is below the
    axial visibility (axial + axial) by at least 0.05. NOTE: the
    visibility half of this claim is claim (3) restated under the
    mapping, not an independent measurement.
(6) Parallel paths: total transmitted amplitude grows strictly with
    the number N of parallel in-phase honeycomb paths (N = 1, 2, 3,
    4, 6, 12), while V stays <= 1; coherent intensity is N times
    the incoherent sum.
(7) Null control: (a) scrambled random phases over 100 paths give
    mean V < 0.15 (200 draws per frozen seed); (b) shuffled turn
    counts -- both paths drawing their turn count from the same
    uniform distribution -- give a transmission ratio of means
    inside [0.8, 1.25], i.e. no straight-vs-zigzag advantage.

v0.1.2 adds the turn-cost (tau) sweep (same law, tau in {0.6, 0.8,
0.95} on BOTH lattices, claims (14)-(18) in the PREREG addendum):
(14) tau-sweep turn cost (slope = log(tau) for every tau, both
lattices), (15) tau-sweep honeycomb visibility (minimum stays at
dm = 3, depth deepens as tau rises), (16) tau-sweep square
visibility (minimum stays at dm = 2, depth deepens as tau rises),
(17) separation (position stays put while depth moves -- the two
jobs of a turn separate), (18) decoherence spot-check at tau =
0.95 on the square lattice (straight + 1-turn pair, falls then
plateaus near 0.64). The tau sweep is a geometry test of the toy,
not a microtubule claim.

v0.1.3 adds the barrier-height (h) sweep (same law, h in {0.0, 0.25,
0.5, 0.75} on BOTH lattices, claims (19)-(22) in the PREREG
addendum): (19) h-sweep honeycomb visibility (minimum stays at
dm = 3 and its depth does NOT move with h -- V_min is h-invariant
because (1 - h)^w is common to both paths and cancels in the
visibility ratio), (20) h-sweep square visibility (minimum stays at
dm = 2, depth h-invariant), (21) h-sweep transmission scaling
(absolute transmission falls as (1 - h)^6 while the turn-cost
slope stays log(0.8)), (22) separation (position and depth stay
put while transmission falls -- the barrier height separates
cleanly from the interference). The h sweep is a geometry test of
the toy, not a microtubule claim.

v0.1.5 adds the disorder-strength (sigma) sweep (same law, sigma in
{0.025, 0.05, 0.1, 0.2} at w = 8, h = 0.5 on BOTH lattices, claims
(27)-(31) in the PREREG addendum): (27) sigma-sweep honeycomb
visibility (minimum stays at dm = 3; its depth follows the
quadrature prediction -- near the analytic value at low sigma,
lifted by the Jensen effect at sigma = 0.2), (28) sigma-sweep
square visibility (minimum stays at dm = 2, depth follows the
quadrature prediction), (29) spread scaling (the per-seed sd of
V_min grows with sigma following the quadrature scaling -- the
test of whether the frozen-vs-second-seed contrast of the w
sweep was luck or law), (30) sigma-sweep transmission
(disorder adds scatter, not drift -- the mean ratio stays
centred on the analytic 0.5^8 while its scatter grows -- and
the turn-cost slope stays log(0.8)), (31) separation
(position stays put while the spread grows -- the disorder
strength separates cleanly from the interference). The sweep
runs on 8-step paths at w = 8, so the sigma = 0.05 row
reproduces the v0.1.4 w = 8 row exactly. The sigma sweep is a
geometry test of the toy, not a microtubule claim.

v0.1.6 adds the 20-seed sigma-depth run (same law, sigma in
{0.025, 0.05, 0.1, 0.2} at w = 8, h = 0.5 on BOTH lattices,
claims (32)-(36) in the PREREG addendum, on 20 fresh frozen
seeds 101-120, with a 20-seed repeat on 121-140): (32)
20-seed honeycomb lift (the Jensen lift is real -- the mean
V_min rise across sigma, barred at last, with the
paired-difference estimator tight enough to test it), (33)
20-seed square lift, (34) 20-seed spread scaling (the sd
ratios hold under tighter bars), (35) 20-seed transmission
(disorder adds scatter, not drift, inside NEW exact-variance
3-sigma bands of the 20-seed product mean -- a new claim
with a new band, never a moved bar; claim (30)'s bands stay
frozen and the v0.1.5 repeat FAIL stays recorded), (36)
separation (the lift is real, the position still stays put).
The 20-seed run is a geometry test of the toy, not a
microtubule claim.

A claim that fails is recorded as FAIL, honestly, with its measured
numbers. The test suite asserts the measurements are as computed and
the verdicts follow from them; it does not move a bar to force a pass.
"""

from __future__ import annotations

import cmath
import math
import random

from . import honeycomb as hc
from . import microtubule as mt
from . import square as sq
from . import superposition as sp

FROZEN_SEEDS = (42, 7, 1234, 2026, 2718)
SECOND_SEEDS = (43, 8, 1235, 2027, 2719)
PILOT_SEED = 99
HEIGHT = 0.5
WIDTH = 6
STEPS = 6
SIGMAS = (0.0, 0.1, 0.3, 0.5, 1.0)
N_DRAWS = 400
NULL_PATHS = 100
NULL_DRAWS = 200
SHUFFLE_DRAWS = 200
PARALLEL_NS = (1, 2, 3, 4, 6, 12)

BAR_TURN_SLOPE_TOL = 0.05
BAR_TURN_R2 = 0.90
BAR_VIS_GAP = 0.05
BAR_DECOH_V05 = 0.85
BAR_MT_RATIO = 2.0
BAR_MT_VIS_GAP = 0.05
BAR_NULL_V = 0.15
BAR_SHUFFLE_LO = 0.8
BAR_SHUFFLE_HI = 1.25
BAR_VIS_MAX = 1.0 + 1e-12
# v0.1.1 square-lattice bars (PREREG.md addendum, frozen before the run).
BAR_SQ_TURN_SLOPE_TOL = 0.05
BAR_SQ_TURN_R2 = 0.90
BAR_SQ_V2_MAX = 0.30
BAR_SQ_V2_MARGIN = 0.2
BAR_SQ_RETURN_TOL = 1e-6
BAR_SQ_DECOH_V05 = 0.68
BAR_SQ_DECOH_DROP = 0.04
BAR_SQ_PLATEAU = (0.55, 0.72)
BAR_SQ_NULL_V = 0.15
BAR_SQ_SHUFFLE_LO = 0.8
BAR_SQ_SHUFFLE_HI = 1.25
# v0.1.2 tau-sweep bars (PREREG.md addendum, frozen before the run).
TAUS = (0.6, 0.8, 0.95)
BAR_TAU_SLOPE_TOL = 0.05
BAR_TAU_R2 = 0.90
# V_min bands per tau (analytic values: honeycomb 0.3654 / 0.1658 /
# 0.0385; square 0.2500 / 0.1111 / 0.0256), keyed by tau.
BAR_TAU_HC_VMIN = {0.6: (0.22, 0.50), 0.8: (0.08, 0.28), 0.95: (0.00, 0.15)}
BAR_TAU_SQ_VMIN = {0.6: (0.12, 0.40), 0.8: (0.03, 0.22), 0.95: (0.00, 0.12)}
BAR_TAU_HC_GAP1 = 0.10   # V_min(0.6) - V_min(0.8), analytic 0.1996
BAR_TAU_HC_GAP2 = 0.05   # V_min(0.8) - V_min(0.95), analytic 0.1274
BAR_TAU_SQ_GAP1 = 0.05   # V_min(0.6) - V_min(0.8), analytic 0.1389
BAR_TAU_SQ_GAP2 = 0.03   # V_min(0.8) - V_min(0.95), analytic 0.0855
BAR_TAU_RETURN_TOL = 1e-6
BAR_TAU_DECOH_V05 = 0.68
BAR_TAU_DECOH_DROP = 0.03
BAR_TAU_PLATEAU = (0.55, 0.72)
# v0.1.3 h-sweep bars (PREREG.md addendum, frozen before the run).
# Analytic V_min at tau = 0.8, the same at every h: honeycomb 0.1658
# (dm = 3), square 0.1111 (dm = 2). Analytic T(h)/T(0) = (1 - h)^6.
HEIGHTS = (0.0, 0.25, 0.5, 0.75)
BAR_H_VMIN_HC = (0.08, 0.28)
BAR_H_VMIN_SQ = (0.03, 0.22)
BAR_H_VMIN_SPREAD = 0.10
BAR_H_RETURN_TOL = 1e-6
BAR_H_T_RATIO = (0.85, 1.20)  # relative to the analytic (1 - h)^6
BAR_H_SLOPE_TOL = 0.05
BAR_H_R2 = 0.90
# v0.1.4 w-sweep bars (PREREG.md addendum, frozen before the run).
# Analytic V_min at tau = 0.8, h = 0.5, the same at every w:
# honeycomb 0.1658 (dm = 3), square 0.1111 (dm = 2). Analytic
# T(w)/T(0) = 0.5^w, T(0) = 1 exactly. The sweep runs on 8-step
# paths (STEPS_W) so every w in {0, 2, 4, 6, 8} is a real block
# of w links (barrier_links clamps w to the edge count).
WIDTHS = (0, 2, 4, 6, 8)
STEPS_W = 8
BAR_W_VMIN_HC = (0.08, 0.28)
BAR_W_VMIN_SQ = (0.03, 0.22)
BAR_W_VMIN_SPREAD = 0.10
BAR_W_RETURN_TOL = 1e-6
BAR_W_T_RATIO = (0.80, 1.25)  # relative to the analytic 0.5^w
BAR_W_SLOPE_TOL = 0.05
BAR_W_R2 = 0.90
# v0.1.5 sigma-sweep bars (PREREG.md addendum, frozen before the run).
# Analytic V_min at tau = 0.8, h = 0.5, w = 8, the same at every
# sigma in the no-disorder limit: honeycomb 0.1658 (dm = 3), square
# 0.1111 (dm = 2). With disorder, quadrature E[V] per sigma:
# honeycomb 0.1657 / 0.1654 / 0.1681 / 0.2042, square 0.1110 /
# 0.1113 / 0.1233 / 0.1779 for sigma = 0.025 / 0.05 / 0.1 / 0.2.
# The V_min bands are quadrature E[V](sigma) +/- max(0.08,
# 3 * sd of the 5-seed mean), rounded outward to two decimals.
# Analytic T(sigma) / 0.5^8 = 1 in expectation; the ratio bands
# are [1 - 3 * 1.2649 * sigma, 1 + 3 * 1.2649 * sigma], rounded
# outward. The sweep runs on 8-step paths (STEPS_SIGMA) at w = 8.
SIGMAS_SWEEP = (0.025, 0.05, 0.1, 0.2)
STEPS_SIGMA = 8
WIDTH_SIGMA = 8
BAR_SIGMA_HC_VMIN = {0.025: (0.08, 0.25), 0.05: (0.08, 0.25),
                     0.1: (0.04, 0.29), 0.2: (0.01, 0.40)}
BAR_SIGMA_SQ_VMIN = {0.025: (0.03, 0.20), 0.05: (0.03, 0.20),
                     0.1: (0.01, 0.24), 0.2: (0.00, 0.35)}
BAR_SIGMA_RETURN_TOL = 1e-6
# Quadrature E[V] per sigma, for reporting the mean rise.
QUAD_SIGMA_HC_EV = {0.025: 0.1657, 0.05: 0.1654, 0.1: 0.1681, 0.2: 0.2042}
QUAD_SIGMA_SQ_EV = {0.025: 0.1110, 0.05: 0.1113, 0.1: 0.1233, 0.2: 0.1779}
# Spread-scaling ratio bars (quadrature predictions: sd(0.2)/sd(0.05)
# 2.86 / 2.63, sd(0.1)/sd(0.025) 3.68 / 3.26, sd(0.2)/sd(0.025)
# 5.70 / 5.14 honeycomb / square).
BAR_SIGMA_SD_RATIO_020_005 = (1.8, 5.0)
BAR_SIGMA_SD_RATIO_010_0025 = (2.2, 6.0)
BAR_SIGMA_SD_RATIO_020_0025 = (3.5, 10.0)
BAR_SIGMA_T_RATIO = {0.025: (0.90, 1.10), 0.05: (0.81, 1.19),
                     0.1: (0.62, 1.38), 0.2: (0.24, 1.76)}
BAR_SIGMA_SLOPE_TOL = 0.05
BAR_SIGMA_R2 = 0.90
# v0.1.6 20-seed sigma-depth bars (PREREG.md addendum, frozen before
# the run). Twenty fresh frozen seeds 101-120 (unseen by every prior
# run: the 100-seed diagnostic saw 1-100, the frozen/second sets sit
# inside 1-100, the pilot is seed 99); the repeat uses 121-140.
# Analytic V_min at tau = 0.8, h = 0.5, w = 8, the same at every
# sigma in the no-disorder limit: honeycomb 0.1658 (dm = 3), square
# 0.1111 (dm = 2). Quadrature E[V] per sigma: honeycomb 0.1657 /
# 0.1654 / 0.1681 / 0.2042, square 0.1110 / 0.1113 / 0.1233 / 0.1779.
# The V_min bands are quadrature E[V](sigma) +/- max(0.08, 3 * sd
# of the 20-seed mean), rounded outward to two decimals.
SEEDS20 = tuple(range(101, 121))
SEEDS20_REPEAT = tuple(range(121, 141))
BAR_SIGMA20_HC_VMIN = {0.025: (0.08, 0.25), 0.05: (0.08, 0.25),
                       0.1: (0.08, 0.25), 0.2: (0.11, 0.30)}
BAR_SIGMA20_SQ_VMIN = {0.025: (0.03, 0.20), 0.05: (0.03, 0.20),
                       0.1: (0.04, 0.21), 0.2: (0.09, 0.27)}
BAR_SIGMA20_RETURN_TOL = 1e-6
# Mean-rise bars (quadrature predictions 0.0385 honeycomb, 0.0669
# square; paired-difference sd of the 20-seed mean 0.0270 / 0.0254).
BAR_SIGMA20_HC_RISE = (0.00, 0.10)
BAR_SIGMA20_SQ_RISE = (0.02, 0.12)
# Spread-scaling ratio bars (quadrature predictions: sd(0.2)/sd(0.05)
# 2.86 / 2.63, sd(0.1)/sd(0.025) 3.68 / 3.26, sd(0.2)/sd(0.025)
# 5.70 / 5.14 honeycomb / square).
BAR_SIGMA20_SD_RATIO_020_005 = (2.0, 4.0)
BAR_SIGMA20_SD_RATIO_010_0025 = (2.6, 5.0)
BAR_SIGMA20_SD_RATIO_020_0025 = (4.0, 8.0)
# Transmission bands: NEW exact-variance 3-sigma bands of the
# 20-seed product mean, [1 - 3 * sd, 1 + 3 * sd] with
# sd = sqrt((1 + sigma^2)^8 - 1) / sqrt(20), rounded outward.
# These belong to claim (35) ONLY; claim (30)'s bands are frozen
# and unchanged, and the v0.1.5 repeat FAIL stays recorded.
BAR_SIGMA20_T_RATIO = {0.025: (0.95, 1.05), 0.05: (0.90, 1.10),
                       0.1: (0.80, 1.20), 0.2: (0.59, 1.41)}
BAR_SIGMA20_SLOPE_TOL = 0.05
BAR_SIGMA20_R2 = 0.90


def _sample_sd(values: list[float]) -> float:
    """Sample standard deviation (ddof = 1) of a list of values."""
    n = len(values)
    mean = sum(values) / n
    return math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1))


def _mean_transmission(path, seeds=FROZEN_SEEDS, extra_turns: int = 0,
                       lattice=None, tau: float = sp.TAU_TURN,
                       height: float = HEIGHT, width: int = WIDTH,
                       disorder_sigma: float = sp.DISORDER_SIGMA) -> float:
    """Mean transmission over the frozen seeds (one disorder draw per
    barrier link per seed). `height` is the barrier height (v0.1.3
    parameter, defaulting to HEIGHT = 0.5, so every earlier call
    reproduces its old result exactly). `width` is the barrier width
    (v0.1.4 parameter, defaulting to WIDTH = 6, so every earlier
    call reproduces its old result exactly). `disorder_sigma` is
    the per-link disorder strength (v0.1.5 parameter, defaulting to
    DISORDER_SIGMA = 0.05, so every earlier call reproduces its old
    result exactly)."""
    ts = [sp.transmission(path, height, width, rng=random.Random(s),
                          extra_turns=extra_turns, lattice=lattice, tau=tau,
                          disorder_sigma=disorder_sigma)
          for s in seeds]
    return float(sum(ts) / len(ts))


def _mean_visibility(paths, seeds=FROZEN_SEEDS, lattice=None,
                     tau: float = sp.TAU_TURN,
                     height: float = HEIGHT, width: int = WIDTH,
                     disorder_sigma: float = sp.DISORDER_SIGMA) -> dict:
    """Mean visibility over the frozen seeds, with the per-seed range.
    `height` is the barrier height (v0.1.3 parameter, defaulting to
    HEIGHT = 0.5). `width` is the barrier width (v0.1.4 parameter,
    defaulting to WIDTH = 6, so every earlier call reproduces its
    old result exactly). `disorder_sigma` is the per-link disorder
    strength (v0.1.5 parameter, defaulting to DISORDER_SIGMA =
    0.05, so every earlier call reproduces its old result exactly)."""
    vs = [sp.superpose(paths, height, width, rng=random.Random(s),
                       lattice=lattice, tau=tau,
                       disorder_sigma=disorder_sigma)["visibility"]
          for s in seeds]
    return {"mean": float(sum(vs) / len(vs)), "min": min(vs), "max": max(vs),
            "per_seed": vs}


def _linfit(x, y):
    """Least-squares slope, intercept, R^2 (stdlib only)."""
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    slope = sxy / sxx if sxx > 0 else 0.0
    intercept = my - slope * mx
    ss_res = sum((yi - (slope * xi + intercept)) ** 2 for xi, yi in zip(x, y))
    ss_tot = sum((yi - my) ** 2 for yi in y)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return float(slope), float(intercept), float(r2)


def claim_geometry() -> dict:
    """(1) The honeycomb geometry is exact."""
    nbs = hc.neighbours(0, 0)
    dists = [math.hypot(*(a - b for a, b in zip(hc.cell_center(*c), hc.cell_center(0, 0))))
             for c in nbs]
    angles = sorted(hc.direction_angle(d) for d in hc.NEIGHBOUR_OFFSETS)
    expected_angles = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
    patch = hc.vertex_patch()
    per = {s: hc.tile_perimeter(s) for s in ("hexagon", "square", "triangle")}
    checks = {
        "n_neighbours": len(nbs) == 6,
        "neighbour_distance_sqrt3": all(abs(d - math.sqrt(3)) < 1e-12 for d in dists),
        "angles_60_deg_steps": all(abs(a - e) < 1e-9
                                   for a, e in zip(angles, expected_angles)),
        "interior_angle_120": hc.INTERIOR_ANGLE_DEG == 120.0,
        "patch_bipartite": patch["bipartite"] is True,
        "patch_24_vertices_30_edges": (patch["n_vertices"], patch["n_edges"]) == (24, 30),
        "patch_12_12": (len(patch["A"]), len(patch["B"])) == (12, 12),
        "hales_order": per["hexagon"] < per["square"] < per["triangle"],
    }
    verdict = "PASS" if all(checks.values()) else "FAIL"
    return {"id": "(1)", "name": "geometry", "verdict": verdict,
            "checks": checks, "perimeters": per}


def claim_turn_cost(seeds=FROZEN_SEEDS, tau: float = sp.TAU_TURN,
                    height: float = HEIGHT, width: int = WIDTH,
                    steps: int = STEPS,
                    disorder_sigma: float = sp.DISORDER_SIGMA) -> dict:
    """(2) Log transmission is linear in the number of 60-degree turns,
    slope = log(tau). At the default tau = 0.8 this is the v0.1.0
    claim; v0.1.2 calls it with tau in {0.6, 0.8, 0.95}; v0.1.3
    calls it with height in {0.0, 0.25, 0.5, 0.75} (the slope is
    h-invariant: (1 - h)^w moves the intercept only); v0.1.4 calls
    it with width in {0, 2, 4, 6, 8} on 8-step paths (the slope is
    w-invariant for the same reason); v0.1.5 calls it with
    disorder_sigma in {0.025, 0.05, 0.1, 0.2} (the slope is
    sigma-invariant: the disorder sum is identical across m)."""
    turns = list(range(0, STEPS))
    log_t = []
    for m in turns:
        path = hc.path_with_turns(steps, m)
        ts = [sp.transmission(path, height, width, rng=random.Random(s),
                              tau=tau, disorder_sigma=disorder_sigma)
              for s in seeds]
        log_t.append(sum(math.log(max(t, 1e-300)) for t in ts) / len(ts))
    slope, _, r2 = _linfit(turns, log_t)
    expected = math.log(tau)
    verdict = ("PASS" if abs(slope - expected) <= BAR_TURN_SLOPE_TOL
               and r2 >= BAR_TURN_R2 else "FAIL")
    return {"id": "(2)", "name": "turn-cost", "verdict": verdict,
            "slope": slope, "expected_slope": expected, "r2": r2,
            "log_t": log_t, "bar_slope_tol": BAR_TURN_SLOPE_TOL,
            "bar_r2": BAR_TURN_R2, "tau": tau, "height": height,
            "width": width, "steps": steps,
            "disorder_sigma": disorder_sigma}


def _visibility_curve(seeds=FROZEN_SEEDS,
                      tau: float = sp.TAU_TURN,
                      height: float = HEIGHT, width: int = WIDTH,
                      steps: int = STEPS,
                      disorder_sigma: float = sp.DISORDER_SIGMA) -> list[float]:
    """Mean V of straight + path_with_turns(m), m = 0..5. `height` is
    the barrier height (v0.1.3 parameter, defaulting to HEIGHT);
    `width` is the barrier width (v0.1.4 parameter, defaulting to
    WIDTH); `steps` is the path length (v0.1.4 passes STEPS_W = 8
    for the w sweep, so every w is a real block of w links).
    `disorder_sigma` is the per-link disorder strength (v0.1.5
    parameter, defaulting to DISORDER_SIGMA = 0.05, so every
    earlier call reproduces its old result exactly)."""
    straight = hc.straight_path((1, 0), steps)
    return [_mean_visibility([straight, hc.path_with_turns(steps, m)], seeds,
                             tau=tau, height=height, width=width,
                             disorder_sigma=disorder_sigma)["mean"]
            for m in range(STEPS)]


def claim_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(3) V(straight + straight) > V(straight + zigzag), and V falls
    strictly as the turn-count difference grows from 0 to 3 turns."""
    straight = hc.straight_path((1, 0), STEPS)
    zigzag = hc.zigzag_path(STEPS)
    v_ss = _mean_visibility([straight, straight], seeds)
    v_sz = _mean_visibility([straight, zigzag], seeds)
    curve = _visibility_curve(seeds)
    gap = v_ss["mean"] - v_sz["mean"]
    falling = all(curve[i] > curve[i + 1] for i in range(3))
    verdict = "PASS" if gap >= BAR_VIS_GAP and falling else "FAIL"
    return {"id": "(3)", "name": "superposition-visibility", "verdict": verdict,
            "v_straight_straight": v_ss, "v_straight_zigzag": v_sz,
            "gap": gap, "bar_gap": BAR_VIS_GAP,
            "curve_dm0_to_5": curve, "falling_dm0_to_3": falling}


def _decoherence_means(sigmas=SIGMAS, seeds=FROZEN_SEEDS,
                       amplitudes=None) -> dict:
    """Mean V of a pair of amplitudes under per-link Gaussian phase
    noise, for each sigma. Each link adds delta ~ N(0, sigma);
    a path's phase noise is the sum over its 6 links; the two paths'
    noises are independent. One Random(seed) per (seed, sigma), so
    the same underlying draws are scaled by sigma (paired).
    `amplitudes` is the pair (default: honeycomb straight +
    straight, V = 1 at sigma = 0); the square claim passes its own
    straight + 1-turn pair."""
    if amplitudes is None:
        a = sp.amplitude(hc.straight_path((1, 0), STEPS), HEIGHT, WIDTH)
        amplitudes = [a, a]
    a1, a2 = amplitudes
    per_sigma = []
    per_seed = []
    for sigma in sigmas:
        seed_means = []
        for s in seeds:
            rng = random.Random(s)
            vs = []
            for _ in range(N_DRAWS):
                d1 = sum(rng.gauss(0.0, sigma) for _ in range(STEPS))
                d2 = sum(rng.gauss(0.0, sigma) for _ in range(STEPS))
                vs.append(sp.visibility([a1 * cmath.exp(1j * d1),
                                         a2 * cmath.exp(1j * d2)]))
            seed_means.append(sum(vs) / len(vs))
        per_seed.append(seed_means)
        per_sigma.append(sum(seed_means) / len(seed_means))
    return {"sigmas": list(sigmas), "mean_v": per_sigma,
            "per_seed": per_seed}


def claim_decoherence(seeds=FROZEN_SEEDS) -> dict:
    """(4) Mean V falls strictly with phase-noise sigma, and
    V(sigma = 0.5) <= 0.85."""
    sweep = _decoherence_means(SIGMAS, seeds)
    means = sweep["mean_v"]
    falling = all(means[i] > means[i + 1] for i in range(len(means) - 1))
    v05 = means[list(SIGMAS).index(0.5)]
    verdict = "PASS" if falling and v05 <= BAR_DECOH_V05 else "FAIL"
    return {"id": "(4)", "name": "decoherence", "verdict": verdict,
            "sweep": sweep, "falling": falling, "v_sigma_0.5": v05,
            "bar_v05": BAR_DECOH_V05}


def claim_microtubule(seeds=FROZEN_SEEDS) -> dict:
    """(5) Axial transmission >= 2x helical transmission, and helical
    visibility (axial + helical) below axial visibility (axial +
    axial). The visibility half is claim (3) under the mapping."""
    axial = mt.axial_path(STEPS)
    helical = mt.helical_path(STEPS)
    t_ax = _mean_transmission(axial, seeds,
                              extra_turns=mt.seam_crossings(axial))
    t_he = _mean_transmission(helical, seeds,
                              extra_turns=mt.seam_crossings(helical))
    ratio = t_ax / t_he if t_he > 0 else float("inf")
    v_ax = _mean_visibility([axial, axial], seeds)
    v_he = _mean_visibility([axial, helical], seeds)
    gap = v_ax["mean"] - v_he["mean"]
    verdict = ("PASS" if ratio >= BAR_MT_RATIO and gap >= BAR_MT_VIS_GAP
               else "FAIL")
    return {"id": "(5)", "name": "microtubule-mapping", "verdict": verdict,
            "t_axial": t_ax, "t_helical": t_he, "ratio": ratio,
            "bar_ratio": BAR_MT_RATIO,
            "v_axial": v_ax, "v_helical": v_he, "gap": gap,
            "bar_gap": BAR_MT_VIS_GAP,
            "turns_axial": hc.turn_count(axial),
            "turns_helical": hc.turn_count(helical),
            "mapping": mt.describe_mapping()}


def claim_parallel() -> dict:
    """(6) Total transmitted amplitude grows strictly with the number
    N of parallel in-phase paths, while V stays <= 1."""
    a = sp.amplitude(hc.straight_path((1, 0), STEPS), HEIGHT, WIDTH)
    rows = [sp.parallel_total(n, a) for n in PARALLEL_NS]
    totals = [r["total_amplitude"] for r in rows]
    increasing = all(abs(totals[i + 1]) > abs(totals[i])
                     for i in range(len(totals) - 1))
    v_ok = all(r["visibility"] <= BAR_VIS_MAX for r in rows)
    ratios = [r["total_intensity"] / r["incoherent_intensity"]
              if r["incoherent_intensity"] > 0 else float("inf")
              for r in rows]
    ratio_ok = all(abs(rt - n) < 1e-9 for rt, n in zip(ratios, PARALLEL_NS))
    verdict = "PASS" if increasing and v_ok and ratio_ok else "FAIL"
    return {"id": "(6)", "name": "parallel-paths", "verdict": verdict,
            "n_paths": list(PARALLEL_NS),
            "total_amplitudes": [abs(t) for t in totals],
            "visibilities": [r["visibility"] for r in rows],
            "coherent_intensity_ratios": ratios,
            "increasing": increasing, "v_ok": v_ok, "ratio_ok": ratio_ok}


def claim_null(seeds=FROZEN_SEEDS) -> dict:
    """(7) Null control. (a) Scrambled random phases over 100 paths
    give mean V < 0.15. (b) Shuffled turn counts give a transmission
    ratio of means inside [0.8, 1.25]."""
    # (a) Random phases.
    seed_means = []
    max_single = 0.0
    for s in seeds:
        rng = random.Random(s)
        vs = []
        for _ in range(NULL_DRAWS):
            ph = [rng.uniform(0.0, 2.0 * math.pi) for _ in range(NULL_PATHS)]
            v = sp.visibility([cmath.exp(1j * p) for p in ph])
            vs.append(v)
            max_single = max(max_single, v)
        seed_means.append(sum(vs) / len(vs))
    mean_null_v = sum(seed_means) / len(seed_means)
    # (b) Shuffled turn counts.
    ratios = []
    for s in seeds:
        rng = random.Random(s)
        ta = [sp.transmission(hc.path_with_turns(STEPS, rng.randint(0, 5)),
                              HEIGHT, WIDTH) for _ in range(SHUFFLE_DRAWS)]
        tb = [sp.transmission(hc.path_with_turns(STEPS, rng.randint(0, 5)),
                              HEIGHT, WIDTH) for _ in range(SHUFFLE_DRAWS)]
        ratios.append((sum(ta) / len(ta)) / (sum(tb) / len(tb)))
    mean_ratio = sum(ratios) / len(ratios)
    verdict = ("PASS" if mean_null_v < BAR_NULL_V
               and BAR_SHUFFLE_LO <= mean_ratio <= BAR_SHUFFLE_HI else "FAIL")
    return {"id": "(7)", "name": "null-control", "verdict": verdict,
            "mean_null_v": mean_null_v, "per_seed_null_v": seed_means,
            "max_single_draw_v": max_single, "bar_null_v": BAR_NULL_V,
            "shuffled_ratio": mean_ratio, "per_seed_ratios": ratios,
            "bar_shuffle": (BAR_SHUFFLE_LO, BAR_SHUFFLE_HI),
            "n_null_paths": NULL_PATHS, "n_null_draws": NULL_DRAWS}


def claim_square_geometry() -> dict:
    """(8) The square geometry is exact."""
    nbs = sq.neighbours(0, 0)
    dists = [math.hypot(*(a - b for a, b in zip(sq.cell_center(*c), sq.cell_center(0, 0))))
             for c in nbs]
    angles = sorted(sq.direction_angle(d) for d in sq.NEIGHBOUR_OFFSETS)
    expected_angles = [0.0, 90.0, 180.0, 270.0]
    patch = sq.checkerboard_patch(3)
    per_sq = hc.tile_perimeter("square")
    per_hex = hc.tile_perimeter("hexagon")
    checks = {
        "n_neighbours": len(nbs) == 4,
        "neighbour_distance_1": all(abs(d - 1.0) < 1e-12 for d in dists),
        "angles_90_deg_steps": all(abs(a - e) < 1e-9
                                   for a, e in zip(angles, expected_angles)),
        "interior_angle_90": sq.INTERIOR_ANGLE_DEG == 90.0,
        "patch_bipartite": patch["bipartite"] is True,
        "patch_9_cells_5_4": (patch["n_cells"], patch["even"],
                              patch["odd"]) == (9, 5, 4),
        "hales_hex_lt_square": per_hex < per_sq,
    }
    verdict = "PASS" if all(checks.values()) else "FAIL"
    return {"id": "(8)", "name": "square-geometry", "verdict": verdict,
            "checks": checks, "perimeter_square": per_sq,
            "perimeter_hexagon": per_hex}


def claim_square_turn_cost(seeds=FROZEN_SEEDS,
                           tau: float = sp.TAU_TURN,
                           height: float = HEIGHT, width: int = WIDTH,
                           steps: int = STEPS,
                           disorder_sigma: float = sp.DISORDER_SIGMA) -> dict:
    """(9) Log transmission is linear in the number of 90-degree turns,
    slope = log(tau). Same law as claim (2); only the lattice changed.
    At the default tau = 0.8 this is the v0.1.1 claim; v0.1.2 calls
    it with tau in {0.6, 0.8, 0.95}; v0.1.3 calls it with height in
    {0.0, 0.25, 0.5, 0.75}; v0.1.4 calls it with width in
    {0, 2, 4, 6, 8} on 8-step paths; v0.1.5 calls it with
    disorder_sigma in {0.025, 0.05, 0.1, 0.2}."""
    turns = list(range(0, STEPS))
    log_t = []
    for m in turns:
        path = sq.path_with_turns(steps, m)
        ts = [sp.transmission(path, height, width, rng=random.Random(s),
                              lattice=sq, tau=tau,
                              disorder_sigma=disorder_sigma) for s in seeds]
        log_t.append(sum(math.log(max(t, 1e-300)) for t in ts) / len(ts))
    slope, _, r2 = _linfit(turns, log_t)
    expected = math.log(tau)
    verdict = ("PASS" if abs(slope - expected) <= BAR_SQ_TURN_SLOPE_TOL
               and r2 >= BAR_SQ_TURN_R2 else "FAIL")
    return {"id": "(9)", "name": "square-turn-cost", "verdict": verdict,
            "slope": slope, "expected_slope": expected, "r2": r2,
            "log_t": log_t, "bar_slope_tol": BAR_SQ_TURN_SLOPE_TOL,
            "bar_r2": BAR_SQ_TURN_R2, "tau": tau, "height": height,
            "width": width, "steps": steps,
            "disorder_sigma": disorder_sigma}


def _square_visibility_curve(seeds=FROZEN_SEEDS,
                             tau: float = sp.TAU_TURN,
                             height: float = HEIGHT, width: int = WIDTH,
                             steps: int = STEPS,
                             disorder_sigma: float = sp.DISORDER_SIGMA) -> list[float]:
    """Mean V of straight + path_with_turns(m) on the square lattice,
    m = 0..4. `height` is the barrier height (v0.1.3 parameter,
    defaulting to HEIGHT); `width` is the barrier width (v0.1.4
    parameter, defaulting to WIDTH); `steps` is the path length
    (v0.1.4 passes STEPS_W = 8 for the w sweep).
    `disorder_sigma` is the per-link disorder strength (v0.1.5
    parameter, defaulting to DISORDER_SIGMA = 0.05, so every
    earlier call reproduces its old result exactly)."""
    straight = sq.straight_path((1, 0), steps)
    return [_mean_visibility([straight, sq.path_with_turns(steps, m)],
                             seeds, lattice=sq, tau=tau, height=height,
                             width=width,
                             disorder_sigma=disorder_sigma)["mean"]
            for m in range(5)]


def claim_square_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(10) On the square lattice V falls strictly for dm = 0, 1, 2 and
    rises strictly for dm = 2, 3, 4; the minimum is at dm = 2
    (V <= 0.30, at least 0.2 below both neighbours) and the full
    return is at dm = 4 (|V - 1| <= 1e-6)."""
    curve = _square_visibility_curve(seeds)
    falling = all(curve[i] > curve[i + 1] for i in range(2))
    rising = all(curve[i] < curve[i + 1] for i in range(2, 4))
    v2 = curve[2]
    v2_ok = (v2 <= BAR_SQ_V2_MAX
             and v2 <= curve[1] - BAR_SQ_V2_MARGIN
             and v2 <= curve[3] - BAR_SQ_V2_MARGIN)
    return_ok = abs(curve[4] - 1.0) <= BAR_SQ_RETURN_TOL
    verdict = "PASS" if falling and rising and v2_ok and return_ok else "FAIL"
    return {"id": "(10)", "name": "square-visibility", "verdict": verdict,
            "curve_dm0_to_4": curve, "falling_dm0_to_2": falling,
            "rising_dm2_to_4": rising, "v_dm2": v2,
            "bar_v2_max": BAR_SQ_V2_MAX, "bar_v2_margin": BAR_SQ_V2_MARGIN,
            "bar_return_tol": BAR_SQ_RETURN_TOL}


def claim_lattice_comparison(seeds=FROZEN_SEEDS) -> dict:
    """(11) The wrap moves with the lattice angle: the square curve's
    minimum is at dm = 2 and its return at dm = 4, while the
    honeycomb curve's minimum is at dm = 3 and its return at dm = 6
    (measured on 7-step paths so 6 turns fit)."""
    sq_curve = _square_visibility_curve(seeds)
    hc_curve = _visibility_curve(seeds)
    argmin_sq = min(range(len(sq_curve)), key=lambda i: sq_curve[i])
    argmin_hc = min(range(len(hc_curve)), key=lambda i: hc_curve[i])
    # Honeycomb return at dm = 6: 7-step straight + 6-turn path.
    hc_return = _mean_visibility(
        [hc.straight_path((1, 0), STEPS + 1),
         hc.path_with_turns(STEPS + 1, STEPS)], seeds)["mean"]
    sq_return_ok = abs(sq_curve[4] - 1.0) <= BAR_SQ_RETURN_TOL
    hc_return_ok = abs(hc_return - 1.0) <= BAR_SQ_RETURN_TOL
    verdict = ("PASS" if argmin_sq == 2 and argmin_hc == 3
               and sq_return_ok and hc_return_ok else "FAIL")
    return {"id": "(11)", "name": "lattice-comparison", "verdict": verdict,
            "argmin_square": argmin_sq, "argmin_honeycomb": argmin_hc,
            "square_curve": sq_curve, "honeycomb_curve": hc_curve,
            "v_square_return_dm4": sq_curve[4],
            "v_honeycomb_return_dm6": hc_return,
            "bar_return_tol": BAR_SQ_RETURN_TOL}


def _square_decoherence_pair() -> list[complex]:
    """The claim (12) pair: square straight + 1-turn path."""
    return [sp.amplitude(sq.straight_path((1, 0), STEPS), HEIGHT, WIDTH,
                         lattice=sq),
            sp.amplitude(sq.path_with_turns(STEPS, 1), HEIGHT, WIDTH,
                         lattice=sq)]


def claim_square_decoherence(seeds=FROZEN_SEEDS) -> dict:
    """(12) On the square lattice, mean V of a straight + 1-turn pair
    falls from its point estimate as phase-noise sigma grows, then
    plateaus near 0.64 (the model predicts a plateau, not a fall to
    zero -- see PREREG addendum). Bars: V(0.5) <= 0.68, V(0.5) at
    least 0.04 below V(0), V(0.3) below V(0), V(1.0) in [0.55, 0.72]."""
    sweep = _decoherence_means(SIGMAS, seeds,
                               amplitudes=_square_decoherence_pair())
    means = sweep["mean_v"]
    v0 = means[0]
    v03 = means[list(SIGMAS).index(0.3)]
    v05 = means[list(SIGMAS).index(0.5)]
    v10 = means[list(SIGMAS).index(1.0)]
    verdict = ("PASS" if v05 <= BAR_SQ_DECOH_V05
               and v05 <= v0 - BAR_SQ_DECOH_DROP
               and v03 < v0
               and BAR_SQ_PLATEAU[0] <= v10 <= BAR_SQ_PLATEAU[1]
               else "FAIL")
    return {"id": "(12)", "name": "square-decoherence", "verdict": verdict,
            "sweep": sweep, "v_sigma_0": v0, "v_sigma_0.5": v05,
            "v_sigma_1.0": v10, "bar_v05": BAR_SQ_DECOH_V05,
            "bar_drop": BAR_SQ_DECOH_DROP,
            "bar_plateau": BAR_SQ_PLATEAU}


def claim_square_null(seeds=FROZEN_SEEDS) -> dict:
    """(13) Square null control. (a) Scrambled random phases over 100
    paths give mean V < 0.15 -- lattice-independent, a replication
    of claim (7a). (b) Shuffled square turn counts give a
    transmission ratio of means inside [0.8, 1.25]."""
    # (a) Random phases.
    seed_means = []
    max_single = 0.0
    for s in seeds:
        rng = random.Random(s)
        vs = []
        for _ in range(NULL_DRAWS):
            ph = [rng.uniform(0.0, 2.0 * math.pi) for _ in range(NULL_PATHS)]
            v = sp.visibility([cmath.exp(1j * p) for p in ph])
            vs.append(v)
            max_single = max(max_single, v)
        seed_means.append(sum(vs) / len(vs))
    mean_null_v = sum(seed_means) / len(seed_means)
    # (b) Shuffled square turn counts.
    ratios = []
    for s in seeds:
        rng = random.Random(s)
        ta = [sp.transmission(sq.path_with_turns(STEPS, rng.randint(0, 5)),
                              HEIGHT, WIDTH, lattice=sq)
              for _ in range(SHUFFLE_DRAWS)]
        tb = [sp.transmission(sq.path_with_turns(STEPS, rng.randint(0, 5)),
                              HEIGHT, WIDTH, lattice=sq)
              for _ in range(SHUFFLE_DRAWS)]
        ratios.append((sum(ta) / len(ta)) / (sum(tb) / len(tb)))
    mean_ratio = sum(ratios) / len(ratios)
    verdict = ("PASS" if mean_null_v < BAR_SQ_NULL_V
               and BAR_SQ_SHUFFLE_LO <= mean_ratio <= BAR_SQ_SHUFFLE_HI
               else "FAIL")
    return {"id": "(13)", "name": "square-null-control", "verdict": verdict,
            "mean_null_v": mean_null_v, "per_seed_null_v": seed_means,
            "max_single_draw_v": max_single, "bar_null_v": BAR_SQ_NULL_V,
            "shuffled_ratio": mean_ratio, "per_seed_ratios": ratios,
            "bar_shuffle": (BAR_SQ_SHUFFLE_LO, BAR_SQ_SHUFFLE_HI),
            "n_null_paths": NULL_PATHS, "n_null_draws": NULL_DRAWS}


def _honeycomb_return_dm6(seeds=FROZEN_SEEDS,
                          tau: float = sp.TAU_TURN,
                          height: float = HEIGHT, width: int = WIDTH,
                          steps: int = STEPS + 1,
                          disorder_sigma: float = sp.DISORDER_SIGMA) -> float:
    """Mean V of the honeycomb return: straight + 6-turn path on
    `steps`-step paths (phase difference 2pi, so V = 1 regardless of
    magnitudes). `height` is the barrier height (v0.1.3 parameter,
    defaulting to HEIGHT); `width` is the barrier width (v0.1.4
    parameter, defaulting to WIDTH); `steps` defaults to STEPS + 1
    = 7, the v0.1.0 treatment. v0.1.4 passes steps = STEPS_W = 8
    for the w sweep (the return fits on the same 8-step paths).
    `disorder_sigma` is the per-link disorder strength (v0.1.5
    parameter, defaulting to DISORDER_SIGMA = 0.05, so every
    earlier call reproduces its old result exactly)."""
    return _mean_visibility(
        [hc.straight_path((1, 0), steps),
         hc.path_with_turns(steps, STEPS)], seeds, tau=tau,
        height=height, width=width,
        disorder_sigma=disorder_sigma)["mean"]


def claim_tau_turn_cost(seeds=FROZEN_SEEDS) -> dict:
    """(14) Tau-sweep turn cost: log transmission is linear in turns
    with slope = log(tau), for every tau in {0.6, 0.8, 0.95} on
    BOTH lattices. Bars: |slope - log(tau)| <= 0.05, R^2 >= 0.90
    for each of the 6 fits."""
    rows = {}
    ok = True
    for lattice_name, lattice in (("honeycomb", hc), ("square", sq)):
        for tau in TAUS:
            if lattice_name == "honeycomb":
                r = claim_turn_cost(seeds, tau=tau)
            else:
                r = claim_square_turn_cost(seeds, tau=tau)
            rows[(lattice_name, tau)] = r
            if r["verdict"] != "PASS":
                ok = False
    return {"id": "(14)", "name": "tau-turn-cost", "verdict": "PASS" if ok else "FAIL",
            "taus": list(TAUS), "fits": rows,
            "bar_slope_tol": BAR_TAU_SLOPE_TOL, "bar_r2": BAR_TAU_R2}


def _tau_curves(seeds=FROZEN_SEEDS) -> dict:
    """Visibility curves per tau on both lattices, with argmins,
    V_min values and returns. Honeycomb: dm 0..5 on 6-step paths,
    return at dm = 6 on 7-step paths. Square: dm 0..4, return at
    dm = 4 (in the curve)."""
    out = {}
    for tau in TAUS:
        hc_curve = _visibility_curve(seeds, tau=tau)
        sq_curve = _square_visibility_curve(seeds, tau=tau)
        out[tau] = {
            "honeycomb_curve": hc_curve,
            "honeycomb_argmin": min(range(len(hc_curve)),
                                    key=lambda i: hc_curve[i]),
            "honeycomb_vmin": min(hc_curve),
            "honeycomb_return": _honeycomb_return_dm6(seeds, tau=tau),
            "square_curve": sq_curve,
            "square_argmin": min(range(len(sq_curve)),
                                 key=lambda i: sq_curve[i]),
            "square_vmin": min(sq_curve),
            "square_return": sq_curve[4],
        }
    return out


def claim_tau_honeycomb_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(15) Tau-sweep honeycomb visibility: the minimum stays at
    dm = 3 for every tau (position set by phase), while its depth
    falls as tau rises toward 1. Bars: argmin = 3 each tau; V_min
    in the per-tau bands; ordering gaps V_min(0.6) - V_min(0.8)
    >= 0.10 and V_min(0.8) - V_min(0.95) >= 0.05; return
    |V(dm = 6) - 1| <= 1e-6 each tau."""
    curves = _tau_curves(seeds)
    vmins = {tau: curves[tau]["honeycomb_vmin"] for tau in TAUS}
    argmins_ok = all(curves[tau]["honeycomb_argmin"] == 3 for tau in TAUS)
    bands_ok = all(BAR_TAU_HC_VMIN[tau][0] <= vmins[tau] <= BAR_TAU_HC_VMIN[tau][1]
                   for tau in TAUS)
    gap1 = vmins[0.6] - vmins[0.8]
    gap2 = vmins[0.8] - vmins[0.95]
    gaps_ok = gap1 >= BAR_TAU_HC_GAP1 and gap2 >= BAR_TAU_HC_GAP2
    returns_ok = all(abs(curves[tau]["honeycomb_return"] - 1.0)
                     <= BAR_TAU_RETURN_TOL for tau in TAUS)
    verdict = ("PASS" if argmins_ok and bands_ok and gaps_ok and returns_ok
               else "FAIL")
    return {"id": "(15)", "name": "tau-honeycomb-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {tau: curves[tau]["honeycomb_argmin"] for tau in TAUS},
            "returns": {tau: curves[tau]["honeycomb_return"] for tau in TAUS},
            "gap_06_08": gap1, "gap_08_095": gap2,
            "bar_vmin_bands": BAR_TAU_HC_VMIN,
            "bar_gap1": BAR_TAU_HC_GAP1, "bar_gap2": BAR_TAU_HC_GAP2,
            "bar_return_tol": BAR_TAU_RETURN_TOL}


def claim_tau_square_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(16) Tau-sweep square visibility: the minimum stays at dm = 2
    for every tau, while its depth falls as tau rises toward 1.
    Bars: argmin = 2 each tau; V_min in the per-tau bands;
    ordering gaps V_min(0.6) - V_min(0.8) >= 0.05 and
    V_min(0.8) - V_min(0.95) >= 0.03; return |V(dm = 4) - 1|
    <= 1e-6 each tau."""
    curves = _tau_curves(seeds)
    vmins = {tau: curves[tau]["square_vmin"] for tau in TAUS}
    argmins_ok = all(curves[tau]["square_argmin"] == 2 for tau in TAUS)
    bands_ok = all(BAR_TAU_SQ_VMIN[tau][0] <= vmins[tau] <= BAR_TAU_SQ_VMIN[tau][1]
                   for tau in TAUS)
    gap1 = vmins[0.6] - vmins[0.8]
    gap2 = vmins[0.8] - vmins[0.95]
    gaps_ok = gap1 >= BAR_TAU_SQ_GAP1 and gap2 >= BAR_TAU_SQ_GAP2
    returns_ok = all(abs(curves[tau]["square_return"] - 1.0)
                     <= BAR_TAU_RETURN_TOL for tau in TAUS)
    verdict = ("PASS" if argmins_ok and bands_ok and gaps_ok and returns_ok
               else "FAIL")
    return {"id": "(16)", "name": "tau-square-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {tau: curves[tau]["square_argmin"] for tau in TAUS},
            "returns": {tau: curves[tau]["square_return"] for tau in TAUS},
            "gap_06_08": gap1, "gap_08_095": gap2,
            "bar_vmin_bands": BAR_TAU_SQ_VMIN,
            "bar_gap1": BAR_TAU_SQ_GAP1, "bar_gap2": BAR_TAU_SQ_GAP2,
            "bar_return_tol": BAR_TAU_RETURN_TOL}


def claim_tau_separation(seeds=FROZEN_SEEDS) -> dict:
    """(17) Separation: the two jobs of a turn separate -- position is
    set by phase (lattice angle), depth by tau (magnitude). Bars:
    argmin honeycomb = 3 and argmin square = 2 at every tau, AND
    the V_min ordering holds on both lattices (same gap bars as
    claims 15 and 16). This claim COMBINES the numbers of claims
    (15) and (16); it is not an independent measurement, stated as
    such (like claim 11, which combines the two curves)."""
    hc_r = claim_tau_honeycomb_visibility(seeds)
    sq_r = claim_tau_square_visibility(seeds)
    position_ok = (all(a == 3 for a in hc_r["argmins"].values())
                   and all(a == 2 for a in sq_r["argmins"].values()))
    depth_ok = (hc_r["gap_06_08"] >= BAR_TAU_HC_GAP1
                and hc_r["gap_08_095"] >= BAR_TAU_HC_GAP2
                and sq_r["gap_06_08"] >= BAR_TAU_SQ_GAP1
                and sq_r["gap_08_095"] >= BAR_TAU_SQ_GAP2)
    verdict = "PASS" if position_ok and depth_ok else "FAIL"
    return {"id": "(17)", "name": "tau-separation", "verdict": verdict,
            "position_ok": position_ok, "depth_ok": depth_ok,
            "honeycomb_argmins": hc_r["argmins"],
            "square_argmins": sq_r["argmins"],
            "honeycomb_v_mins": hc_r["v_mins"],
            "square_v_mins": sq_r["v_mins"],
            "combination_of": ["(15)", "(16)"]}


def _square_decoherence_pair_tau(tau: float) -> list[complex]:
    """The claim (18) pair: square straight + 1-turn path at `tau`."""
    return [sp.amplitude(sq.straight_path((1, 0), STEPS), HEIGHT, WIDTH,
                         lattice=sq, tau=tau),
            sp.amplitude(sq.path_with_turns(STEPS, 1), HEIGHT, WIDTH,
                         lattice=sq, tau=tau)]


def claim_tau_decoherence(seeds=FROZEN_SEEDS) -> dict:
    """(18) Decoherence spot-check at tau = 0.95 (square): mean V of a
    straight + 1-turn pair falls from its point estimate as
    phase-noise sigma grows, then plateaus near 0.64 (the model
    predicts a plateau, not a fall to zero -- see PREREG addendum).
    Bars (drop-based, as claim 12, NOT strict monotonicity):
    V(0.5) <= 0.68, V(0.5) at least 0.03 below V(0), V(0.3) below
    V(0), V(1.0) in [0.55, 0.72]."""
    pair = _square_decoherence_pair_tau(0.95)
    sweep = _decoherence_means(SIGMAS, seeds, amplitudes=pair)
    means = sweep["mean_v"]
    v0 = means[0]
    v03 = means[list(SIGMAS).index(0.3)]
    v05 = means[list(SIGMAS).index(0.5)]
    v10 = means[list(SIGMAS).index(1.0)]
    verdict = ("PASS" if v05 <= BAR_TAU_DECOH_V05
               and v05 <= v0 - BAR_TAU_DECOH_DROP
               and v03 < v0
               and BAR_TAU_PLATEAU[0] <= v10 <= BAR_TAU_PLATEAU[1]
               else "FAIL")
    return {"id": "(18)", "name": "tau-decoherence", "verdict": verdict,
            "sweep": sweep, "tau": 0.95, "v_sigma_0": v0,
            "v_sigma_0.5": v05, "v_sigma_1.0": v10,
            "bar_v05": BAR_TAU_DECOH_V05, "bar_drop": BAR_TAU_DECOH_DROP,
            "bar_plateau": BAR_TAU_PLATEAU}


def _h_curves(seeds=FROZEN_SEEDS) -> dict:
    """Visibility curves per barrier height h on both lattices, with
    argmins, V_min values and returns. Honeycomb: dm 0..5 on 6-step
    paths, return at dm = 6 on 7-step paths. Square: dm 0..4,
    return at dm = 4 (in the curve). tau = 0.8 throughout."""
    out = {}
    for h in HEIGHTS:
        hc_curve = _visibility_curve(seeds, height=h)
        sq_curve = _square_visibility_curve(seeds, height=h)
        out[h] = {
            "honeycomb_curve": hc_curve,
            "honeycomb_argmin": min(range(len(hc_curve)),
                                    key=lambda i: hc_curve[i]),
            "honeycomb_vmin": min(hc_curve),
            "honeycomb_return": _honeycomb_return_dm6(seeds, height=h),
            "square_curve": sq_curve,
            "square_argmin": min(range(len(sq_curve)),
                                 key=lambda i: sq_curve[i]),
            "square_vmin": min(sq_curve),
            "square_return": sq_curve[4],
        }
    return out


def claim_h_honeycomb_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(19) h-sweep honeycomb visibility: the minimum stays at dm = 3
    for every h (position set by phase, not by barrier height), and
    its depth does NOT move with h -- V_min is h-invariant, because
    (1 - h)^w is common to both paths and cancels in the visibility
    ratio. Bars: argmin = 3 each h; V_min in [0.08, 0.28] each h
    (analytic 0.1658); max_h V_min - min_h V_min <= 0.10; return
    |V(dm = 6) - 1| <= 1e-6 each h."""
    curves = _h_curves(seeds)
    vmins = {h: curves[h]["honeycomb_vmin"] for h in HEIGHTS}
    argmins_ok = all(curves[h]["honeycomb_argmin"] == 3 for h in HEIGHTS)
    bands_ok = all(BAR_H_VMIN_HC[0] <= vmins[h] <= BAR_H_VMIN_HC[1]
                   for h in HEIGHTS)
    spread = max(vmins.values()) - min(vmins.values())
    spread_ok = spread <= BAR_H_VMIN_SPREAD
    returns_ok = all(abs(curves[h]["honeycomb_return"] - 1.0)
                     <= BAR_H_RETURN_TOL for h in HEIGHTS)
    verdict = ("PASS" if argmins_ok and bands_ok and spread_ok
               and returns_ok else "FAIL")
    return {"id": "(19)", "name": "h-honeycomb-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {h: curves[h]["honeycomb_argmin"] for h in HEIGHTS},
            "returns": {h: curves[h]["honeycomb_return"] for h in HEIGHTS},
            "vmin_spread": spread, "analytic_vmin": 0.1658,
            "bar_vmin_band": BAR_H_VMIN_HC,
            "bar_spread": BAR_H_VMIN_SPREAD,
            "bar_return_tol": BAR_H_RETURN_TOL}


def claim_h_square_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(20) h-sweep square visibility: the minimum stays at dm = 2 for
    every h, and its depth does NOT move with h. Bars: argmin = 2
    each h; V_min in [0.03, 0.22] each h (analytic 0.1111);
    max_h V_min - min_h V_min <= 0.10; return |V(dm = 4) - 1|
    <= 1e-6 each h."""
    curves = _h_curves(seeds)
    vmins = {h: curves[h]["square_vmin"] for h in HEIGHTS}
    argmins_ok = all(curves[h]["square_argmin"] == 2 for h in HEIGHTS)
    bands_ok = all(BAR_H_VMIN_SQ[0] <= vmins[h] <= BAR_H_VMIN_SQ[1]
                   for h in HEIGHTS)
    spread = max(vmins.values()) - min(vmins.values())
    spread_ok = spread <= BAR_H_VMIN_SPREAD
    returns_ok = all(abs(curves[h]["square_return"] - 1.0)
                     <= BAR_H_RETURN_TOL for h in HEIGHTS)
    verdict = ("PASS" if argmins_ok and bands_ok and spread_ok
               and returns_ok else "FAIL")
    return {"id": "(20)", "name": "h-square-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {h: curves[h]["square_argmin"] for h in HEIGHTS},
            "returns": {h: curves[h]["square_return"] for h in HEIGHTS},
            "vmin_spread": spread, "analytic_vmin": 0.1111,
            "bar_vmin_band": BAR_H_VMIN_SQ,
            "bar_spread": BAR_H_VMIN_SPREAD,
            "bar_return_tol": BAR_H_RETURN_TOL}


def claim_h_transmission(seeds=FROZEN_SEEDS) -> dict:
    """(21) h-sweep transmission scaling: absolute transmission falls
    as (1 - h)^6 while the turn-cost slope stays log(0.8) -- the
    barrier cuts the magnitude, not the geometry. Bars: mean
    straight-path transmission over frozen seeds (honeycomb): for
    h in {0.25, 0.5, 0.75}, T(h) / T(0) within [0.85, 1.20] times
    the analytic (1 - h)^6; turn-cost slope: for each h,
    |slope - log(0.8)| <= 0.05 and R^2 >= 0.90, m = 0..5. The
    square fits use the same draws and the same law, so they
    replicate the honeycomb fits exactly -- reported as a
    replication, not an independent measurement."""
    straight = hc.straight_path((1, 0), STEPS)
    t0 = _mean_transmission(straight, seeds, height=0.0)
    ratios = {}
    rels = {}
    for h in HEIGHTS[1:]:
        th = _mean_transmission(straight, seeds, height=h)
        ratios[h] = th / t0 if t0 > 0 else float("inf")
        rels[h] = ratios[h] / (1.0 - h) ** WIDTH
    ratios_ok = all(BAR_H_T_RATIO[0] <= rels[h] <= BAR_H_T_RATIO[1]
                    for h in HEIGHTS[1:])
    hc_fits = {}
    sq_fits = {}
    fits_ok = True
    for h in HEIGHTS:
        hc_fits[h] = claim_turn_cost(seeds, height=h)
        sq_fits[h] = claim_square_turn_cost(seeds, height=h)
        if hc_fits[h]["verdict"] != "PASS" or sq_fits[h]["verdict"] != "PASS":
            fits_ok = False
    verdict = "PASS" if ratios_ok and fits_ok else "FAIL"
    return {"id": "(21)", "name": "h-transmission-scaling", "verdict": verdict,
            "t_straight_h0": t0,
            "t_ratios": ratios, "analytic_ratios": {h: (1.0 - h) ** WIDTH
                                                    for h in HEIGHTS[1:]},
            "relative_ratios": rels, "bar_ratio": BAR_H_T_RATIO,
            "honeycomb_fits": hc_fits, "square_fits": sq_fits,
            "bar_slope_tol": BAR_H_SLOPE_TOL, "bar_r2": BAR_H_R2}


def claim_h_separation(seeds=FROZEN_SEEDS) -> dict:
    """(22) Separation: the barrier height separates cleanly from the
    interference -- position (argmin) and depth (V_min) are
    h-invariant on both lattices, while absolute transmission falls
    by (1 - h)^6. Bars: argmin honeycomb = 3 and argmin square = 2
    at every h, AND the V_min spread across h <= 0.10 on both
    lattices, AND the transmission ratios inside [0.85, 1.20] x
    analytic. This claim COMBINES the numbers of claims (19), (20)
    and (21); it is not an independent measurement, stated as such
    (like claim 17, which combines claims 15 and 16)."""
    hc_r = claim_h_honeycomb_visibility(seeds)
    sq_r = claim_h_square_visibility(seeds)
    tr_r = claim_h_transmission(seeds)
    position_ok = (all(a == 3 for a in hc_r["argmins"].values())
                   and all(a == 2 for a in sq_r["argmins"].values()))
    depth_ok = (hc_r["vmin_spread"] <= BAR_H_VMIN_SPREAD
                and sq_r["vmin_spread"] <= BAR_H_VMIN_SPREAD)
    transmission_ok = tr_r["verdict"] == "PASS"
    verdict = ("PASS" if position_ok and depth_ok and transmission_ok
               else "FAIL")
    return {"id": "(22)", "name": "h-separation", "verdict": verdict,
            "position_ok": position_ok, "depth_ok": depth_ok,
            "transmission_ok": transmission_ok,
            "honeycomb_argmins": hc_r["argmins"],
            "square_argmins": sq_r["argmins"],
            "honeycomb_v_mins": hc_r["v_mins"],
            "square_v_mins": sq_r["v_mins"],
            "honeycomb_vmin_spread": hc_r["vmin_spread"],
            "square_vmin_spread": sq_r["vmin_spread"],
            "t_ratios": tr_r["t_ratios"],
            "combination_of": ["(19)", "(20)", "(21)"]}


def _w_curves(seeds=FROZEN_SEEDS) -> dict:
    """Visibility curves and returns for the v0.1.4 w sweep, on
    8-step paths at h = 0.5, tau = 0.8: w in {0, 2, 4, 6, 8}. The
    8-step paths make every w a real block of w links
    (barrier_links clamps w to the edge count); the w = 6 row
    reproduces the 6-step w = 6 numbers exactly (tested)."""
    out = {}
    for w in WIDTHS:
        hc_curve = _visibility_curve(seeds, width=w, steps=STEPS_W)
        sq_curve = _square_visibility_curve(seeds, width=w, steps=STEPS_W)
        out[w] = {
            "honeycomb_curve": hc_curve,
            "honeycomb_argmin": min(range(len(hc_curve)),
                                    key=lambda i: hc_curve[i]),
            "honeycomb_vmin": min(hc_curve),
            "honeycomb_return": _honeycomb_return_dm6(seeds, width=w,
                                                      steps=STEPS_W),
            "square_curve": sq_curve,
            "square_argmin": min(range(len(sq_curve)),
                                 key=lambda i: sq_curve[i]),
            "square_vmin": min(sq_curve),
            "square_return": sq_curve[4],
        }
    return out


def claim_w_honeycomb_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(23) w-sweep honeycomb visibility: the minimum stays at dm = 3
    for every w (position set by phase, not by barrier width), and
    its depth moves only by disorder growth -- V_min is w-invariant
    in the no-disorder limit, because (1 - h)^w is common to both
    paths and cancels in the visibility ratio, but raising w adds
    more disorder factors per path. Bars: argmin = 3 each w;
    V_min in [0.08, 0.28] each w (analytic 0.1658); max_w V_min -
    min_w V_min <= 0.10; return |V(dm = 6) - 1| <= 1e-6 each w
    (measured on 8-step paths)."""
    curves = _w_curves(seeds)
    vmins = {w: curves[w]["honeycomb_vmin"] for w in WIDTHS}
    argmins_ok = all(curves[w]["honeycomb_argmin"] == 3 for w in WIDTHS)
    bands_ok = all(BAR_W_VMIN_HC[0] <= vmins[w] <= BAR_W_VMIN_HC[1]
                   for w in WIDTHS)
    spread = max(vmins.values()) - min(vmins.values())
    spread_ok = spread <= BAR_W_VMIN_SPREAD
    returns_ok = all(abs(curves[w]["honeycomb_return"] - 1.0)
                     <= BAR_W_RETURN_TOL for w in WIDTHS)
    verdict = ("PASS" if argmins_ok and bands_ok and spread_ok
               and returns_ok else "FAIL")
    return {"id": "(23)", "name": "w-honeycomb-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {w: curves[w]["honeycomb_argmin"] for w in WIDTHS},
            "returns": {w: curves[w]["honeycomb_return"] for w in WIDTHS},
            "vmin_spread": spread, "analytic_vmin": 0.1658,
            "bar_vmin_band": BAR_W_VMIN_HC,
            "bar_spread": BAR_W_VMIN_SPREAD,
            "bar_return_tol": BAR_W_RETURN_TOL}


def claim_w_square_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(24) w-sweep square visibility: the minimum stays at dm = 2 for
    every w, and its depth moves only by disorder growth. Bars:
    argmin = 2 each w; V_min in [0.03, 0.22] each w (analytic
    0.1111); max_w V_min - min_w V_min <= 0.10; return
    |V(dm = 4) - 1| <= 1e-6 each w."""
    curves = _w_curves(seeds)
    vmins = {w: curves[w]["square_vmin"] for w in WIDTHS}
    argmins_ok = all(curves[w]["square_argmin"] == 2 for w in WIDTHS)
    bands_ok = all(BAR_W_VMIN_SQ[0] <= vmins[w] <= BAR_W_VMIN_SQ[1]
                   for w in WIDTHS)
    spread = max(vmins.values()) - min(vmins.values())
    spread_ok = spread <= BAR_W_VMIN_SPREAD
    returns_ok = all(abs(curves[w]["square_return"] - 1.0)
                     <= BAR_W_RETURN_TOL for w in WIDTHS)
    verdict = ("PASS" if argmins_ok and bands_ok and spread_ok
               and returns_ok else "FAIL")
    return {"id": "(24)", "name": "w-square-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {w: curves[w]["square_argmin"] for w in WIDTHS},
            "returns": {w: curves[w]["square_return"] for w in WIDTHS},
            "vmin_spread": spread, "analytic_vmin": 0.1111,
            "bar_vmin_band": BAR_W_VMIN_SQ,
            "bar_spread": BAR_W_VMIN_SPREAD,
            "bar_return_tol": BAR_W_RETURN_TOL}


def claim_w_transmission(seeds=FROZEN_SEEDS) -> dict:
    """(25) w-sweep transmission scaling: absolute transmission falls
    as 0.5^w while the turn-cost slope stays log(0.8) -- the
    barrier width cuts the magnitude, not the geometry. Bars: mean
    straight-path transmission over frozen seeds (honeycomb, on
    8-step paths): for w in {2, 4, 6, 8}, T(w) / T(0) within
    [0.80, 1.25] times the analytic 0.5^w, where T(0) = 1 exactly;
    turn-cost slope: for each w, |slope - log(0.8)| <= 0.05 and
    R^2 >= 0.90, m = 0..5. The square fits use the same draws and
    the same law, so they replicate the honeycomb fits exactly --
    reported as a replication, not an independent measurement."""
    straight = hc.straight_path((1, 0), STEPS_W)
    t0 = _mean_transmission(straight, seeds, width=0)
    ratios = {}
    rels = {}
    for w in WIDTHS[1:]:
        tw = _mean_transmission(straight, seeds, width=w)
        ratios[w] = tw / t0 if t0 > 0 else float("inf")
        rels[w] = ratios[w] / 0.5 ** w
    ratios_ok = all(BAR_W_T_RATIO[0] <= rels[w] <= BAR_W_T_RATIO[1]
                    for w in WIDTHS[1:])
    hc_fits = {}
    sq_fits = {}
    fits_ok = True
    for w in WIDTHS:
        hc_fits[w] = claim_turn_cost(seeds, width=w, steps=STEPS_W)
        sq_fits[w] = claim_square_turn_cost(seeds, width=w, steps=STEPS_W)
        if hc_fits[w]["verdict"] != "PASS" or sq_fits[w]["verdict"] != "PASS":
            fits_ok = False
    verdict = "PASS" if ratios_ok and fits_ok else "FAIL"
    return {"id": "(25)", "name": "w-transmission-scaling", "verdict": verdict,
            "t_straight_w0": t0,
            "t_ratios": ratios, "analytic_ratios": {w: 0.5 ** w
                                                    for w in WIDTHS[1:]},
            "relative_ratios": rels, "bar_ratio": BAR_W_T_RATIO,
            "honeycomb_fits": hc_fits, "square_fits": sq_fits,
            "bar_slope_tol": BAR_W_SLOPE_TOL, "bar_r2": BAR_W_R2}


def claim_w_separation(seeds=FROZEN_SEEDS) -> dict:
    """(26) Separation: the barrier width separates cleanly from the
    interference -- position (argmin) and depth (V_min) show no
    systematic w-dependence on either lattice, while absolute
    transmission falls by 0.5^w. Bars: argmin honeycomb = 3 and
    argmin square = 2 at every w, AND the V_min spread across w
    <= 0.10 on both lattices, AND the transmission ratios inside
    [0.80, 1.25] x analytic. This claim COMBINES the numbers of
    claims (23), (24) and (25); it is not an independent
    measurement, stated as such (like claim 22, which combines
    claims 19, 20 and 21)."""
    hc_r = claim_w_honeycomb_visibility(seeds)
    sq_r = claim_w_square_visibility(seeds)
    tr_r = claim_w_transmission(seeds)
    position_ok = (all(a == 3 for a in hc_r["argmins"].values())
                   and all(a == 2 for a in sq_r["argmins"].values()))
    depth_ok = (hc_r["vmin_spread"] <= BAR_W_VMIN_SPREAD
                and sq_r["vmin_spread"] <= BAR_W_VMIN_SPREAD)
    transmission_ok = tr_r["verdict"] == "PASS"
    verdict = ("PASS" if position_ok and depth_ok and transmission_ok
               else "FAIL")
    return {"id": "(26)", "name": "w-separation", "verdict": verdict,
            "position_ok": position_ok, "depth_ok": depth_ok,
            "transmission_ok": transmission_ok,
            "honeycomb_argmins": hc_r["argmins"],
            "square_argmins": sq_r["argmins"],
            "honeycomb_v_mins": hc_r["v_mins"],
            "square_v_mins": sq_r["v_mins"],
            "honeycomb_vmin_spread": hc_r["vmin_spread"],
            "square_vmin_spread": sq_r["vmin_spread"],
            "t_ratios": tr_r["t_ratios"],
            "combination_of": ["(23)", "(24)", "(25)"]}


def _sigma_curves(seeds=FROZEN_SEEDS) -> dict:
    """Visibility curves and returns for the v0.1.5 sigma sweep, on
    8-step paths at w = 8, h = 0.5, tau = 0.8: sigma in {0.025,
    0.05, 0.1, 0.2}. Also the per-seed V at the minimum (dm = 3
    honeycomb, dm = 2 square) and its sample sd across seeds --
    the spread whose growth with sigma is claim (29)."""
    out = {}
    for sigma in SIGMAS_SWEEP:
        hc_curve = _visibility_curve(seeds, width=WIDTH_SIGMA,
                                     steps=STEPS_SIGMA,
                                     disorder_sigma=sigma)
        sq_curve = _square_visibility_curve(seeds, width=WIDTH_SIGMA,
                                            steps=STEPS_SIGMA,
                                            disorder_sigma=sigma)
        hc_straight = hc.straight_path((1, 0), STEPS_SIGMA)
        hc_min_path = hc.path_with_turns(STEPS_SIGMA, 3)
        sq_straight = sq.straight_path((1, 0), STEPS_SIGMA)
        sq_min_path = sq.path_with_turns(STEPS_SIGMA, 2)
        hc_per_seed = [_mean_visibility([hc_straight, hc_min_path],
                                        seeds=(s,), width=WIDTH_SIGMA,
                                        disorder_sigma=sigma)["mean"]
                       for s in seeds]
        sq_per_seed = [_mean_visibility([sq_straight, sq_min_path],
                                        seeds=(s,), lattice=sq,
                                        width=WIDTH_SIGMA,
                                        disorder_sigma=sigma)["mean"]
                       for s in seeds]
        out[sigma] = {
            "honeycomb_curve": hc_curve,
            "honeycomb_argmin": min(range(len(hc_curve)),
                                    key=lambda i: hc_curve[i]),
            "honeycomb_vmin": min(hc_curve),
            "honeycomb_return": _honeycomb_return_dm6(
                seeds, width=WIDTH_SIGMA, steps=STEPS_SIGMA,
                disorder_sigma=sigma),
            "honeycomb_per_seed_vmin": hc_per_seed,
            "honeycomb_sd_vmin": _sample_sd(hc_per_seed),
            "square_curve": sq_curve,
            "square_argmin": min(range(len(sq_curve)),
                                 key=lambda i: sq_curve[i]),
            "square_vmin": min(sq_curve),
            "square_return": sq_curve[4],
            "square_per_seed_vmin": sq_per_seed,
            "square_sd_vmin": _sample_sd(sq_per_seed),
        }
    return out


def claim_sigma_honeycomb_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(27) sigma-sweep honeycomb visibility: the minimum stays at
    dm = 3 for every sigma (position set by phase, not by disorder
    strength), and its depth follows the quadrature prediction --
    near the analytic value at low sigma, lifted by the Jensen
    effect at sigma = 0.2. Bars: argmin = 3 each sigma; V_min in
    the per-sigma bands; return |V(dm = 6) - 1| <= 1e-6 each sigma.
    The mean rise V_min(0.2) - V_min(0.025) is REPORTED with its
    quadrature prediction (0.0385), not barred: the paired-difference
    estimator's sd (~0.07) is larger than the predicted rise (see
    PREREG.md)."""
    curves = _sigma_curves(seeds)
    vmins = {sigma: curves[sigma]["honeycomb_vmin"] for sigma in SIGMAS_SWEEP}
    argmins_ok = all(curves[sigma]["honeycomb_argmin"] == 3
                     for sigma in SIGMAS_SWEEP)
    bands_ok = all(BAR_SIGMA_HC_VMIN[sigma][0] <= vmins[sigma]
                   <= BAR_SIGMA_HC_VMIN[sigma][1] for sigma in SIGMAS_SWEEP)
    returns_ok = all(abs(curves[sigma]["honeycomb_return"] - 1.0)
                     <= BAR_SIGMA_RETURN_TOL for sigma in SIGMAS_SWEEP)
    rise = vmins[0.2] - vmins[0.025]
    verdict = "PASS" if argmins_ok and bands_ok and returns_ok else "FAIL"
    return {"id": "(27)", "name": "sigma-honeycomb-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {sigma: curves[sigma]["honeycomb_argmin"]
                        for sigma in SIGMAS_SWEEP},
            "returns": {sigma: curves[sigma]["honeycomb_return"]
                        for sigma in SIGMAS_SWEEP},
            "vmin_rise_020_0025": rise,
            "quad_rise": QUAD_SIGMA_HC_EV[0.2] - QUAD_SIGMA_HC_EV[0.025],
            "analytic_vmin": 0.1658,
            "bar_vmin_bands": BAR_SIGMA_HC_VMIN,
            "bar_return_tol": BAR_SIGMA_RETURN_TOL}


def claim_sigma_square_visibility(seeds=FROZEN_SEEDS) -> dict:
    """(28) sigma-sweep square visibility: the minimum stays at
    dm = 2 for every sigma, and its depth follows the quadrature
    prediction. Bars: argmin = 2 each sigma; V_min in the
    per-sigma bands; return |V(dm = 4) - 1| <= 1e-6 each sigma.
    The mean rise V_min(0.2) - V_min(0.025) is REPORTED with its
    quadrature prediction (0.0669), not barred (see PREREG.md)."""
    curves = _sigma_curves(seeds)
    vmins = {sigma: curves[sigma]["square_vmin"] for sigma in SIGMAS_SWEEP}
    argmins_ok = all(curves[sigma]["square_argmin"] == 2
                     for sigma in SIGMAS_SWEEP)
    bands_ok = all(BAR_SIGMA_SQ_VMIN[sigma][0] <= vmins[sigma]
                   <= BAR_SIGMA_SQ_VMIN[sigma][1] for sigma in SIGMAS_SWEEP)
    returns_ok = all(abs(curves[sigma]["square_return"] - 1.0)
                     <= BAR_SIGMA_RETURN_TOL for sigma in SIGMAS_SWEEP)
    rise = vmins[0.2] - vmins[0.025]
    verdict = "PASS" if argmins_ok and bands_ok and returns_ok else "FAIL"
    return {"id": "(28)", "name": "sigma-square-visibility", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {sigma: curves[sigma]["square_argmin"]
                        for sigma in SIGMAS_SWEEP},
            "returns": {sigma: curves[sigma]["square_return"]
                        for sigma in SIGMAS_SWEEP},
            "vmin_rise_020_0025": rise,
            "quad_rise": QUAD_SIGMA_SQ_EV[0.2] - QUAD_SIGMA_SQ_EV[0.025],
            "analytic_vmin": 0.1111,
            "bar_vmin_bands": BAR_SIGMA_SQ_VMIN,
            "bar_return_tol": BAR_SIGMA_RETURN_TOL}


def claim_sigma_spread(seeds=FROZEN_SEEDS) -> dict:
    """(29) Spread scaling: the per-seed sd of V_min grows with sigma
    following the quadrature scaling -- the test of whether the
    frozen-vs-second-seed contrast of the w sweep was luck or law.
    Bars: the ordering sd(0.025) < sd(0.05) < sd(0.1) < sd(0.2)
    holds on BOTH lattices, AND the ratios sd(0.2) / sd(0.05) in
    [1.8, 5.0], sd(0.1) / sd(0.025) in [2.2, 6.0], sd(0.2) /
    sd(0.025) in [3.5, 10.0], on BOTH lattices (quadrature
    predictions 2.86 / 2.63, 3.68 / 3.26, 5.70 / 5.14 honeycomb /
    square). The sds are sample sds (ddof = 1) of the per-seed V
    at the minimum across the 5 frozen seeds, computed from the
    same seeds at both sigmas (paired draws)."""
    curves = _sigma_curves(seeds)
    hc_sd = {sigma: curves[sigma]["honeycomb_sd_vmin"] for sigma in SIGMAS_SWEEP}
    sq_sd = {sigma: curves[sigma]["square_sd_vmin"] for sigma in SIGMAS_SWEEP}

    def _ratios(sd):
        return {"r020_005": sd[0.2] / sd[0.05],
                "r010_0025": sd[0.1] / sd[0.025],
                "r020_0025": sd[0.2] / sd[0.025]}

    hc_ratios = _ratios(hc_sd)
    sq_ratios = _ratios(sq_sd)
    ordering_ok = (hc_sd[0.025] < hc_sd[0.05] < hc_sd[0.1] < hc_sd[0.2]
                   and sq_sd[0.025] < sq_sd[0.05] < sq_sd[0.1] < sq_sd[0.2])
    ratios_ok = (
        BAR_SIGMA_SD_RATIO_020_005[0] <= hc_ratios["r020_005"] <= BAR_SIGMA_SD_RATIO_020_005[1]
        and BAR_SIGMA_SD_RATIO_020_005[0] <= sq_ratios["r020_005"] <= BAR_SIGMA_SD_RATIO_020_005[1]
        and BAR_SIGMA_SD_RATIO_010_0025[0] <= hc_ratios["r010_0025"] <= BAR_SIGMA_SD_RATIO_010_0025[1]
        and BAR_SIGMA_SD_RATIO_010_0025[0] <= sq_ratios["r010_0025"] <= BAR_SIGMA_SD_RATIO_010_0025[1]
        and BAR_SIGMA_SD_RATIO_020_0025[0] <= hc_ratios["r020_0025"] <= BAR_SIGMA_SD_RATIO_020_0025[1]
        and BAR_SIGMA_SD_RATIO_020_0025[0] <= sq_ratios["r020_0025"] <= BAR_SIGMA_SD_RATIO_020_0025[1])
    verdict = "PASS" if ordering_ok and ratios_ok else "FAIL"
    return {"id": "(29)", "name": "sigma-spread-scaling", "verdict": verdict,
            "honeycomb_sds": hc_sd, "square_sds": sq_sd,
            "honeycomb_ratios": hc_ratios, "square_ratios": sq_ratios,
            "ordering_ok": ordering_ok, "ratios_ok": ratios_ok,
            "bar_ratio_020_005": BAR_SIGMA_SD_RATIO_020_005,
            "bar_ratio_010_0025": BAR_SIGMA_SD_RATIO_010_0025,
            "bar_ratio_020_0025": BAR_SIGMA_SD_RATIO_020_0025}


def claim_sigma_transmission(seeds=FROZEN_SEEDS) -> dict:
    """(30) sigma-sweep transmission: disorder adds scatter, not
    drift -- the mean ratio stays centred on the analytic 0.5^8 at
    every sigma, while its scatter grows -- and the turn-cost slope
    stays log(0.8). Bars: mean straight-path transmission over
    frozen seeds (honeycomb, on 8-step paths): for sigma in
    {0.025, 0.05, 0.1, 0.2}, T(sigma) / 0.5^8 within the per-sigma
    [1 - 3 * 1.2649 * sigma, 1 + 3 * 1.2649 * sigma] bands;
    turn-cost slope: for each sigma, |slope - log(0.8)| <= 0.05
    and R^2 >= 0.90, m = 0..5. The square fits replicate the
    honeycomb fits exactly -- reported as a replication, not an
    independent measurement."""
    straight = hc.straight_path((1, 0), STEPS_SIGMA)
    analytic = 0.5 ** WIDTH_SIGMA
    ratios = {}
    for sigma in SIGMAS_SWEEP:
        t = _mean_transmission(straight, seeds, width=WIDTH_SIGMA,
                               disorder_sigma=sigma)
        ratios[sigma] = t / analytic
    ratios_ok = all(BAR_SIGMA_T_RATIO[sigma][0] <= ratios[sigma]
                    <= BAR_SIGMA_T_RATIO[sigma][1] for sigma in SIGMAS_SWEEP)
    hc_fits = {}
    sq_fits = {}
    fits_ok = True
    for sigma in SIGMAS_SWEEP:
        hc_fits[sigma] = claim_turn_cost(seeds, width=WIDTH_SIGMA,
                                         steps=STEPS_SIGMA,
                                         disorder_sigma=sigma)
        sq_fits[sigma] = claim_square_turn_cost(seeds, width=WIDTH_SIGMA,
                                                steps=STEPS_SIGMA,
                                                disorder_sigma=sigma)
        if hc_fits[sigma]["verdict"] != "PASS" or sq_fits[sigma]["verdict"] != "PASS":
            fits_ok = False
    verdict = "PASS" if ratios_ok and fits_ok else "FAIL"
    return {"id": "(30)", "name": "sigma-transmission", "verdict": verdict,
            "t_ratios": ratios, "analytic_ratio": analytic,
            "bar_ratio": BAR_SIGMA_T_RATIO,
            "honeycomb_fits": hc_fits, "square_fits": sq_fits,
            "bar_slope_tol": BAR_SIGMA_SLOPE_TOL, "bar_r2": BAR_SIGMA_R2}


def claim_sigma_separation(seeds=FROZEN_SEEDS) -> dict:
    """(31) Separation: the disorder strength separates cleanly from
    the interference -- position (argmin) stays put on both lattices
    at every sigma, while the per-seed spread of the depth grows
    with sigma as predicted and transmission stays centred on the
    analytic value. Bars: argmin honeycomb = 3 and argmin square =
    2 at every sigma, AND the spread ordering and ratio bars of
    claim (29), AND the transmission ratio bands of claim (30).
    This claim COMBINES the numbers of claims (27), (28), (29) and
    (30); it is not an independent measurement, stated as such
    (like claim 26, which combines claims 23, 24 and 25)."""
    hc_r = claim_sigma_honeycomb_visibility(seeds)
    sq_r = claim_sigma_square_visibility(seeds)
    sp_r = claim_sigma_spread(seeds)
    tr_r = claim_sigma_transmission(seeds)
    position_ok = (all(a == 3 for a in hc_r["argmins"].values())
                   and all(a == 2 for a in sq_r["argmins"].values()))
    spread_ok = sp_r["verdict"] == "PASS"
    transmission_ok = tr_r["verdict"] == "PASS"
    verdict = "PASS" if position_ok and spread_ok and transmission_ok else "FAIL"
    return {"id": "(31)", "name": "sigma-separation", "verdict": verdict,
            "position_ok": position_ok, "spread_ok": spread_ok,
            "transmission_ok": transmission_ok,
            "honeycomb_argmins": hc_r["argmins"],
            "square_argmins": sq_r["argmins"],
            "honeycomb_v_mins": hc_r["v_mins"],
            "square_v_mins": sq_r["v_mins"],
            "honeycomb_sds": sp_r["honeycomb_sds"],
            "square_sds": sp_r["square_sds"],
            "t_ratios": tr_r["t_ratios"],
            "combination_of": ["(27)", "(28)", "(29)", "(30)"]}


def claim_sigma20_honeycomb_visibility(seeds=SEEDS20) -> dict:
    """(32) 20-seed honeycomb: the Jensen lift is real. On 20 fresh
    seeds the mean V_min at dm = 3 rises with sigma from 0.025 to
    0.2 by the quadrature amount -- the lift the 5-seed frozen mean
    could not show (-0.0024) and the second-seed mean overshot
    (+0.1820). Bars: argmin = 3 each sigma; V_min in the per-sigma
    20-seed bands; return |V(dm = 6) - 1| <= 1e-6 each sigma; the
    mean rise V_min(0.2) - V_min(0.025) in [0.00, 0.10]
    (quadrature prediction 0.0385, paired-difference sd of the
    20-seed mean 0.0270)."""
    curves = _sigma_curves(seeds)
    vmins = {sigma: curves[sigma]["honeycomb_vmin"] for sigma in SIGMAS_SWEEP}
    argmins_ok = all(curves[sigma]["honeycomb_argmin"] == 3
                     for sigma in SIGMAS_SWEEP)
    bands_ok = all(BAR_SIGMA20_HC_VMIN[sigma][0] <= vmins[sigma]
                   <= BAR_SIGMA20_HC_VMIN[sigma][1] for sigma in SIGMAS_SWEEP)
    returns_ok = all(abs(curves[sigma]["honeycomb_return"] - 1.0)
                     <= BAR_SIGMA20_RETURN_TOL for sigma in SIGMAS_SWEEP)
    rise = vmins[0.2] - vmins[0.025]
    rise_ok = BAR_SIGMA20_HC_RISE[0] <= rise <= BAR_SIGMA20_HC_RISE[1]
    verdict = ("PASS" if argmins_ok and bands_ok and returns_ok and rise_ok
               else "FAIL")
    return {"id": "(32)", "name": "sigma20-honeycomb-lift", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {sigma: curves[sigma]["honeycomb_argmin"]
                        for sigma in SIGMAS_SWEEP},
            "returns": {sigma: curves[sigma]["honeycomb_return"]
                        for sigma in SIGMAS_SWEEP},
            "vmin_rise_020_0025": rise,
            "quad_rise": QUAD_SIGMA_HC_EV[0.2] - QUAD_SIGMA_HC_EV[0.025],
            "analytic_vmin": 0.1658,
            "bar_vmin_bands": BAR_SIGMA20_HC_VMIN,
            "bar_rise": BAR_SIGMA20_HC_RISE,
            "bar_return_tol": BAR_SIGMA20_RETURN_TOL,
            "seeds": list(seeds)}


def claim_sigma20_square_visibility(seeds=SEEDS20) -> dict:
    """(33) 20-seed square: the Jensen lift is real. On 20 fresh
    seeds the mean V_min at dm = 2 rises with sigma by the
    quadrature amount. Bars: argmin = 2 each sigma; V_min in the
    per-sigma 20-seed bands; return |V(dm = 4) - 1| <= 1e-6 each
    sigma; the mean rise V_min(0.2) - V_min(0.025) in [0.02, 0.12]
    (quadrature prediction 0.0669, paired-difference sd of the
    20-seed mean 0.0254)."""
    curves = _sigma_curves(seeds)
    vmins = {sigma: curves[sigma]["square_vmin"] for sigma in SIGMAS_SWEEP}
    argmins_ok = all(curves[sigma]["square_argmin"] == 2
                     for sigma in SIGMAS_SWEEP)
    bands_ok = all(BAR_SIGMA20_SQ_VMIN[sigma][0] <= vmins[sigma]
                   <= BAR_SIGMA20_SQ_VMIN[sigma][1] for sigma in SIGMAS_SWEEP)
    returns_ok = all(abs(curves[sigma]["square_return"] - 1.0)
                     <= BAR_SIGMA20_RETURN_TOL for sigma in SIGMAS_SWEEP)
    rise = vmins[0.2] - vmins[0.025]
    rise_ok = BAR_SIGMA20_SQ_RISE[0] <= rise <= BAR_SIGMA20_SQ_RISE[1]
    verdict = ("PASS" if argmins_ok and bands_ok and returns_ok and rise_ok
               else "FAIL")
    return {"id": "(33)", "name": "sigma20-square-lift", "verdict": verdict,
            "curves": curves, "v_mins": vmins,
            "argmins": {sigma: curves[sigma]["square_argmin"]
                        for sigma in SIGMAS_SWEEP},
            "returns": {sigma: curves[sigma]["square_return"]
                        for sigma in SIGMAS_SWEEP},
            "vmin_rise_020_0025": rise,
            "quad_rise": QUAD_SIGMA_SQ_EV[0.2] - QUAD_SIGMA_SQ_EV[0.025],
            "analytic_vmin": 0.1111,
            "bar_vmin_bands": BAR_SIGMA20_SQ_VMIN,
            "bar_rise": BAR_SIGMA20_SQ_RISE,
            "bar_return_tol": BAR_SIGMA20_RETURN_TOL,
            "seeds": list(seeds)}


def claim_sigma20_spread(seeds=SEEDS20) -> dict:
    """(34) 20-seed spread scaling: the per-seed sd of V_min grows
    with sigma following the quadrature scaling, and the tighter
    20-seed estimator lets the ratio bars tighten accordingly --
    the spread law survives its sharper test. Bars: the ordering
    sd(0.025) < sd(0.05) < sd(0.1) < sd(0.2) holds on BOTH
    lattices, AND the ratios sd(0.2) / sd(0.05) in [2.0, 4.0],
    sd(0.1) / sd(0.025) in [2.6, 5.0], sd(0.2) / sd(0.025) in
    [4.0, 8.0], on BOTH lattices (quadrature predictions 2.86 /
    2.63, 3.68 / 3.26, 5.70 / 5.14 honeycomb / square). The sds
    are sample sds (ddof = 1) of the per-seed V at the minimum
    across the 20 frozen seeds, computed from the same seeds at
    both sigmas (paired draws)."""
    curves = _sigma_curves(seeds)
    hc_sd = {sigma: curves[sigma]["honeycomb_sd_vmin"] for sigma in SIGMAS_SWEEP}
    sq_sd = {sigma: curves[sigma]["square_sd_vmin"] for sigma in SIGMAS_SWEEP}

    def _ratios(sd):
        return {"r020_005": sd[0.2] / sd[0.05],
                "r010_0025": sd[0.1] / sd[0.025],
                "r020_0025": sd[0.2] / sd[0.025]}

    hc_ratios = _ratios(hc_sd)
    sq_ratios = _ratios(sq_sd)
    ordering_ok = (hc_sd[0.025] < hc_sd[0.05] < hc_sd[0.1] < hc_sd[0.2]
                   and sq_sd[0.025] < sq_sd[0.05] < sq_sd[0.1] < sq_sd[0.2])
    ratios_ok = (
        BAR_SIGMA20_SD_RATIO_020_005[0] <= hc_ratios["r020_005"] <= BAR_SIGMA20_SD_RATIO_020_005[1]
        and BAR_SIGMA20_SD_RATIO_020_005[0] <= sq_ratios["r020_005"] <= BAR_SIGMA20_SD_RATIO_020_005[1]
        and BAR_SIGMA20_SD_RATIO_010_0025[0] <= hc_ratios["r010_0025"] <= BAR_SIGMA20_SD_RATIO_010_0025[1]
        and BAR_SIGMA20_SD_RATIO_010_0025[0] <= sq_ratios["r010_0025"] <= BAR_SIGMA20_SD_RATIO_010_0025[1]
        and BAR_SIGMA20_SD_RATIO_020_0025[0] <= hc_ratios["r020_0025"] <= BAR_SIGMA20_SD_RATIO_020_0025[1]
        and BAR_SIGMA20_SD_RATIO_020_0025[0] <= sq_ratios["r020_0025"] <= BAR_SIGMA20_SD_RATIO_020_0025[1])
    verdict = "PASS" if ordering_ok and ratios_ok else "FAIL"
    return {"id": "(34)", "name": "sigma20-spread-scaling", "verdict": verdict,
            "honeycomb_sds": hc_sd, "square_sds": sq_sd,
            "honeycomb_ratios": hc_ratios, "square_ratios": sq_ratios,
            "ordering_ok": ordering_ok, "ratios_ok": ratios_ok,
            "bar_ratio_020_005": BAR_SIGMA20_SD_RATIO_020_005,
            "bar_ratio_010_0025": BAR_SIGMA20_SD_RATIO_010_0025,
            "bar_ratio_020_0025": BAR_SIGMA20_SD_RATIO_020_0025,
            "seeds": list(seeds)}


def claim_sigma20_transmission(seeds=SEEDS20) -> dict:
    """(35) 20-seed transmission: disorder adds scatter, not drift --
    the mean ratio stays centred on the analytic 0.5^8 at every
    sigma, inside the NEW exact-variance 3-sigma bands of the
    20-seed product mean -- and the turn-cost slope stays log(0.8).
    Bars: mean straight-path transmission over the 20 frozen seeds
    (honeycomb, on 8-step paths): for sigma in {0.025, 0.05, 0.1,
    0.2}, T(sigma) / 0.5^8 within [0.95, 1.05] / [0.90, 1.10] /
    [0.80, 1.20] / [0.59, 1.41] respectively (the [1 - 3 * sd,
    1 + 3 * sd] bands with sd = sqrt((1 + sigma^2)^8 - 1) /
    sqrt(20), rounded outward); turn-cost slope: for each sigma,
    |slope - log(0.8)| <= 0.05 and R^2 >= 0.90, m = 0..5. The
    square fits replicate the honeycomb fits exactly -- reported
    as a replication, not an independent measurement. NOTE: these
    bands are NEW (claim 35 only). Claim (30)'s bands are frozen
    and unchanged, and the v0.1.5 repeat FAIL stays recorded."""
    straight = hc.straight_path((1, 0), STEPS_SIGMA)
    analytic = 0.5 ** WIDTH_SIGMA
    ratios = {}
    for sigma in SIGMAS_SWEEP:
        t = _mean_transmission(straight, seeds, width=WIDTH_SIGMA,
                               disorder_sigma=sigma)
        ratios[sigma] = t / analytic
    ratios_ok = all(BAR_SIGMA20_T_RATIO[sigma][0] <= ratios[sigma]
                    <= BAR_SIGMA20_T_RATIO[sigma][1] for sigma in SIGMAS_SWEEP)
    hc_fits = {}
    sq_fits = {}
    fits_ok = True
    for sigma in SIGMAS_SWEEP:
        hc_fits[sigma] = claim_turn_cost(seeds, width=WIDTH_SIGMA,
                                         steps=STEPS_SIGMA,
                                         disorder_sigma=sigma)
        sq_fits[sigma] = claim_square_turn_cost(seeds, width=WIDTH_SIGMA,
                                                steps=STEPS_SIGMA,
                                                disorder_sigma=sigma)
        if hc_fits[sigma]["verdict"] != "PASS" or sq_fits[sigma]["verdict"] != "PASS":
            fits_ok = False
    verdict = "PASS" if ratios_ok and fits_ok else "FAIL"
    return {"id": "(35)", "name": "sigma20-transmission", "verdict": verdict,
            "t_ratios": ratios, "analytic_ratio": analytic,
            "bar_ratio": BAR_SIGMA20_T_RATIO,
            "honeycomb_fits": hc_fits, "square_fits": sq_fits,
            "bar_slope_tol": BAR_SIGMA20_SLOPE_TOL, "bar_r2": BAR_SIGMA20_R2,
            "seeds": list(seeds)}


def claim_sigma20_separation(seeds=SEEDS20) -> dict:
    """(36) Separation: the Jensen lift is a real mean effect on 20
    fresh seeds on both lattices, while the position (argmin) still
    stays put at every sigma, the spread still grows as predicted,
    and transmission still stays centred on the analytic value.
    Bars: argmin honeycomb = 3 and argmin square = 2 at every
    sigma, AND the mean rises inside [0.00, 0.10] (honeycomb) and
    [0.02, 0.12] (square), AND the spread ordering and ratio bars
    of claim (34), AND the transmission ratio bands of claim (35).
    This claim COMBINES the numbers of claims (32), (33), (34) and
    (35); it is not an independent measurement, stated as such
    (like claim 31, which combines claims 27, 28, 29 and 30)."""
    hc_r = claim_sigma20_honeycomb_visibility(seeds)
    sq_r = claim_sigma20_square_visibility(seeds)
    sp_r = claim_sigma20_spread(seeds)
    tr_r = claim_sigma20_transmission(seeds)
    position_ok = (all(a == 3 for a in hc_r["argmins"].values())
                   and all(a == 2 for a in sq_r["argmins"].values()))
    rise_ok = (BAR_SIGMA20_HC_RISE[0] <= hc_r["vmin_rise_020_0025"]
               <= BAR_SIGMA20_HC_RISE[1]
               and BAR_SIGMA20_SQ_RISE[0] <= sq_r["vmin_rise_020_0025"]
               <= BAR_SIGMA20_SQ_RISE[1])
    spread_ok = sp_r["verdict"] == "PASS"
    transmission_ok = tr_r["verdict"] == "PASS"
    verdict = ("PASS" if position_ok and rise_ok and spread_ok
               and transmission_ok else "FAIL")
    return {"id": "(36)", "name": "sigma20-separation", "verdict": verdict,
            "position_ok": position_ok, "rise_ok": rise_ok,
            "spread_ok": spread_ok, "transmission_ok": transmission_ok,
            "honeycomb_argmins": hc_r["argmins"],
            "square_argmins": sq_r["argmins"],
            "honeycomb_v_mins": hc_r["v_mins"],
            "square_v_mins": sq_r["v_mins"],
            "honeycomb_rises": hc_r["vmin_rise_020_0025"],
            "square_rises": sq_r["vmin_rise_020_0025"],
            "honeycomb_sds": sp_r["honeycomb_sds"],
            "square_sds": sp_r["square_sds"],
            "t_ratios": tr_r["t_ratios"],
            "combination_of": ["(32)", "(33)", "(34)", "(35)"],
            "seeds": list(seeds)}


def repeat_20seeds(seeds=SEEDS20_REPEAT) -> dict:
    """Repeat the v0.1.6 headline sweeps (claims 32 and 33, the claim
    34 spread scaling, and the claim 35 transmission ratios) on a
    second set of 20 fresh seeds, for mean and spread against the
    frozen-seed run. The repeat is checked against the SAME bars
    as the frozen run (like every previous version's repeat)."""
    return {"seeds": list(seeds),
            "sigma20_honeycomb_visibility":
                claim_sigma20_honeycomb_visibility(seeds),
            "sigma20_square_visibility":
                claim_sigma20_square_visibility(seeds),
            "sigma20_spread": claim_sigma20_spread(seeds),
            "sigma20_transmission": claim_sigma20_transmission(seeds)}


def evaluate_all(seeds=FROZEN_SEEDS) -> list[dict]:
    """Run every claim on the given seeds. Bars are frozen; verdicts
    are measured. Claims (32)-(36) always run on their own frozen
    20-seed set SEEDS20 (101-120), whatever `seeds` is -- that set
    is part of their preregistration, not a parameter of this call."""
    return [
        claim_geometry(),
        claim_turn_cost(seeds),
        claim_visibility(seeds),
        claim_decoherence(seeds),
        claim_microtubule(seeds),
        claim_parallel(),
        claim_null(seeds),
        claim_square_geometry(),
        claim_square_turn_cost(seeds),
        claim_square_visibility(seeds),
        claim_lattice_comparison(seeds),
        claim_square_decoherence(seeds),
        claim_square_null(seeds),
        claim_tau_turn_cost(seeds),
        claim_tau_honeycomb_visibility(seeds),
        claim_tau_square_visibility(seeds),
        claim_tau_separation(seeds),
        claim_tau_decoherence(seeds),
        claim_h_honeycomb_visibility(seeds),
        claim_h_square_visibility(seeds),
        claim_h_transmission(seeds),
        claim_h_separation(seeds),
        claim_w_honeycomb_visibility(seeds),
        claim_w_square_visibility(seeds),
        claim_w_transmission(seeds),
        claim_w_separation(seeds),
        claim_sigma_honeycomb_visibility(seeds),
        claim_sigma_square_visibility(seeds),
        claim_sigma_spread(seeds),
        claim_sigma_transmission(seeds),
        claim_sigma_separation(seeds),
        claim_sigma20_honeycomb_visibility(),
        claim_sigma20_square_visibility(),
        claim_sigma20_spread(),
        claim_sigma20_transmission(),
        claim_sigma20_separation(),
    ]


def repeat_headline(seeds=SECOND_SEEDS) -> dict:
    """Repeat the headline sweeps (claims 3 and 4, and square claims
    10 and 12) on a second seed set, for mean and spread against the
    frozen-seed run. v0.1.2 also repeats the tau curves (claims 15
    and 16) and the tau decoherence spot check (claim 18). v0.1.3
    also repeats the h curves (claims 19 and 20) and the h
    transmission scaling (claim 21). v0.1.4 also repeats the w
    curves (claims 23 and 24) and the w transmission scaling
    (claim 25). v0.1.5 also repeats the sigma curves (claims 27 and
    28), the sigma spread scaling (claim 29) and the sigma
    transmission ratios (claim 30)."""
    return {"seeds": list(seeds),
            "visibility": claim_visibility(seeds),
            "decoherence": claim_decoherence(seeds),
            "square_visibility": claim_square_visibility(seeds),
            "square_decoherence": claim_square_decoherence(seeds),
            "tau_honeycomb_visibility": claim_tau_honeycomb_visibility(seeds),
            "tau_square_visibility": claim_tau_square_visibility(seeds),
            "tau_decoherence": claim_tau_decoherence(seeds),
            "h_honeycomb_visibility": claim_h_honeycomb_visibility(seeds),
            "h_square_visibility": claim_h_square_visibility(seeds),
            "h_transmission": claim_h_transmission(seeds),
            "w_honeycomb_visibility": claim_w_honeycomb_visibility(seeds),
            "w_square_visibility": claim_w_square_visibility(seeds),
            "w_transmission": claim_w_transmission(seeds),
            "sigma_honeycomb_visibility": claim_sigma_honeycomb_visibility(seeds),
            "sigma_square_visibility": claim_sigma_square_visibility(seeds),
            "sigma_spread": claim_sigma_spread(seeds),
            "sigma_transmission": claim_sigma_transmission(seeds)}


def report(results: list[dict], repeat: dict | None = None,
           repeat20: dict | None = None) -> str:
    """The measured claims table, with the numbers. Claims (32)-(36)
    run on the 20-seed set 101-120 (their labels say so); the
    20-seed repeat runs on seeds 121-140."""
    lines = ["Bee superposition on a microtubule map -- measured claims "
             "(bars frozen before evaluation, seeds {42, 7, 1234, 2026, 2718})",
             ""]
    for r in results:
        if r["id"] == "(1)":
            failed = [k for k, v in r["checks"].items() if not v]
            lines.append(f"(1) geometry: {r['verdict']} -- "
                         f"{'all 8 checks exact' if not failed else 'FAILED: ' + ', '.join(failed)} "
                         f"(perimeters hex {r['perimeters']['hexagon']:.4f} < "
                         f"square {r['perimeters']['square']:.4f} < "
                         f"triangle {r['perimeters']['triangle']:.4f})")
        elif r["id"] == "(2)":
            lines.append(f"(2) turn-cost: {r['verdict']} -- slope "
                         f"{r['slope']:.4f}, expected log(0.8) = {r['expected_slope']:.4f}, "
                         f"R^2 = {r['r2']:.4f} (bars |slope - expected| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(3)":
            lines.append(f"(3) superposition-visibility: {r['verdict']} -- "
                         f"V(s+s) = {r['v_straight_straight']['mean']:.4f}, "
                         f"V(s+z) = {r['v_straight_zigzag']['mean']:.4f}, "
                         f"gap {r['gap']:.4f} (bar >= {r['bar_gap']}); "
                         f"V falls strictly for dm 0..3: {r['falling_dm0_to_3']}; "
                         f"full curve dm 0..5: "
                         + ", ".join(f"{v:.3f}" for v in r["curve_dm0_to_5"])
                         + " (rises at dm 4-5: phase wraps past pi)")
        elif r["id"] == "(4)":
            lines.append(f"(4) decoherence: {r['verdict']} -- mean V by sigma: "
                         + ", ".join(f"{s}:{v:.3f}" for s, v in
                                     zip(r["sweep"]["sigmas"], r["sweep"]["mean_v"]))
                         + f"; strictly falling: {r['falling']}; "
                         f"V(0.5) = {r['v_sigma_0.5']:.4f} (bar <= {r['bar_v05']})")
        elif r["id"] == "(5)":
            lines.append(f"(5) microtubule-mapping: {r['verdict']} -- "
                         f"T_axial = {r['t_axial']:.5f} ({r['turns_axial']} turns), "
                         f"T_helical = {r['t_helical']:.5f} ({r['turns_helical']} turns), "
                         f"ratio {r['ratio']:.2f} (bar >= {r['bar_ratio']}); "
                         f"V_axial = {r['v_axial']['mean']:.4f}, "
                         f"V_helical = {r['v_helical']['mean']:.4f}, "
                         f"gap {r['gap']:.4f} (bar >= {r['bar_gap']}); "
                         f"axial advance 48 nm, helical advance 24 nm, "
                         f"helical wrap 3/13 of the cylinder")
        elif r["id"] == "(6)":
            lines.append(f"(6) parallel-paths: {r['verdict']} -- total amplitude "
                         + ", ".join(f"{a:.3f}" for a in r["total_amplitudes"])
                         + f" for N = {', '.join(str(n) for n in r['n_paths'])} "
                         f"(strictly increasing: {r['increasing']}); "
                         f"V = {r['visibilities'][0]:.4f} for all N; "
                         f"coherent/incoherent intensity = N: {r['ratio_ok']}")
        elif r["id"] == "(7)":
            lines.append(f"(7) null-control: {r['verdict']} -- random-phase mean V = "
                         f"{r['mean_null_v']:.4f} (bar < {r['bar_null_v']}; "
                         f"max single draw {r['max_single_draw_v']:.4f}); "
                         f"shuffled turn-count ratio of means = "
                         f"{r['shuffled_ratio']:.4f} "
                         f"(bar [{r['bar_shuffle'][0]}, {r['bar_shuffle'][1]}])")
        elif r["id"] == "(8)":
            failed = [k for k, v in r["checks"].items() if not v]
            lines.append(f"(8) square-geometry: {r['verdict']} -- "
                         f"{'all 7 checks exact' if not failed else 'FAILED: ' + ', '.join(failed)} "
                         f"(perimeter square {r['perimeter_square']:.4f}, "
                         f"hex {r['perimeter_hexagon']:.4f})")
        elif r["id"] == "(9)":
            lines.append(f"(9) square-turn-cost: {r['verdict']} -- slope "
                         f"{r['slope']:.4f}, expected log(0.8) = {r['expected_slope']:.4f}, "
                         f"R^2 = {r['r2']:.4f} (bars |slope - expected| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(10)":
            lines.append(f"(10) square-visibility: {r['verdict']} -- curve dm 0..4: "
                         + ", ".join(f"{v:.3f}" for v in r["curve_dm0_to_4"])
                         + f" (falling 0..2: {r['falling_dm0_to_2']}, rising 2..4: {r['rising_dm2_to_4']}); "
                         f"V(dm=2) = {r['v_dm2']:.4f} (bar <= {r['bar_v2_max']}); "
                         f"|V(dm=4) - 1| = {abs(r['curve_dm0_to_4'][4] - 1.0):.2e} (bar <= {r['bar_return_tol']:.0e})")
        elif r["id"] == "(11)":
            lines.append(f"(11) lattice-comparison: {r['verdict']} -- "
                         f"argmin square = {r['argmin_square']} (curve: "
                         + ", ".join(f"{v:.3f}" for v in r["square_curve"])
                         + f"), argmin honeycomb = {r['argmin_honeycomb']} (curve: "
                         + ", ".join(f"{v:.3f}" for v in r["honeycomb_curve"])
                         + f"); V square return dm=4 = {r['v_square_return_dm4']:.4f}, "
                         f"V honeycomb return dm=6 = {r['v_honeycomb_return_dm6']:.4f} "
                         f"(bar |V - 1| <= {r['bar_return_tol']:.0e})")
        elif r["id"] == "(12)":
            lines.append(f"(12) square-decoherence: {r['verdict']} -- mean V by sigma: "
                         + ", ".join(f"{s}:{v:.3f}" for s, v in
                                     zip(r["sweep"]["sigmas"], r["sweep"]["mean_v"]))
                         + f"; V(0.5) = {r['v_sigma_0.5']:.4f} (bar <= {r['bar_v05']}, "
                         f"drop from V(0) = {r['v_sigma_0'] - r['v_sigma_0.5']:.4f}, bar >= {r['bar_drop']}); "
                         f"V(1.0) = {r['v_sigma_1.0']:.4f} (plateau band {r['bar_plateau']})")
        elif r["id"] == "(13)":
            lines.append(f"(13) square-null-control: {r['verdict']} -- random-phase mean V = "
                         f"{r['mean_null_v']:.4f} (bar < {r['bar_null_v']}; "
                         f"max single draw {r['max_single_draw_v']:.4f}); "
                         f"shuffled square turn-count ratio of means = "
                         f"{r['shuffled_ratio']:.4f} "
                         f"(bar [{r['bar_shuffle'][0]}, {r['bar_shuffle'][1]}])")
        elif r["id"] == "(14)":
            fits = "; ".join(
                f"{lat} tau={tau}: slope {f['slope']:.4f} (expected {f['expected_slope']:.4f}), R^2 = {f['r2']:.4f}"
                for (lat, tau), f in sorted(r["fits"].items(),
                                            key=lambda kv: (kv[0][0], kv[0][1])))
            lines.append(f"(14) tau-turn-cost: {r['verdict']} -- " + fits
                         + f" (bars |slope - log(tau)| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(15)":
            curves = "; ".join(
                f"tau={tau}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][tau]["honeycomb_curve"])
                + f", argmin={r['argmins'][tau]}, V_min={r['v_mins'][tau]:.4f}, return={r['returns'][tau]:.4f}"
                for tau in sorted(r["curves"]))
            lines.append(f"(15) tau-honeycomb-visibility: {r['verdict']} -- " + curves
                         + f"; gaps V_min(0.6)-V_min(0.8)={r['gap_06_08']:.4f} (bar >= {r['bar_gap1']}), "
                         f"V_min(0.8)-V_min(0.95)={r['gap_08_095']:.4f} (bar >= {r['bar_gap2']}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(16)":
            curves = "; ".join(
                f"tau={tau}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][tau]["square_curve"])
                + f", argmin={r['argmins'][tau]}, V_min={r['v_mins'][tau]:.4f}, return={r['returns'][tau]:.4f}"
                for tau in sorted(r["curves"]))
            lines.append(f"(16) tau-square-visibility: {r['verdict']} -- " + curves
                         + f"; gaps V_min(0.6)-V_min(0.8)={r['gap_06_08']:.4f} (bar >= {r['bar_gap1']}), "
                         f"V_min(0.8)-V_min(0.95)={r['gap_08_095']:.4f} (bar >= {r['bar_gap2']}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(17)":
            lines.append(f"(17) tau-separation: {r['verdict']} -- position stays put: "
                         f"honeycomb argmins {r['honeycomb_argmins']}, square argmins {r['square_argmins']}; "
                         f"depth moves: honeycomb V_min "
                         + ", ".join(f"{tau}:{v:.4f}" for tau, v in sorted(r["honeycomb_v_mins"].items()))
                         + ", square V_min "
                         + ", ".join(f"{tau}:{v:.4f}" for tau, v in sorted(r["square_v_mins"].items()))
                         + f" (combination of claims {', '.join(r['combination_of'])}, not independent)")
        elif r["id"] == "(18)":
            lines.append(f"(18) tau-decoherence (square, tau={r['tau']}): {r['verdict']} -- mean V by sigma: "
                         + ", ".join(f"{s}:{v:.3f}" for s, v in
                                     zip(r["sweep"]["sigmas"], r["sweep"]["mean_v"]))
                         + f"; V(0.5) = {r['v_sigma_0.5']:.4f} (bar <= {r['bar_v05']}, "
                         f"drop from V(0) = {r['v_sigma_0'] - r['v_sigma_0.5']:.4f}, bar >= {r['bar_drop']}); "
                         f"V(1.0) = {r['v_sigma_1.0']:.4f} (plateau band {r['bar_plateau']})")
        elif r["id"] == "(19)":
            curves = "; ".join(
                f"h={h}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][h]["honeycomb_curve"])
                + f", argmin={r['argmins'][h]}, V_min={r['v_mins'][h]:.4f}, return={r['returns'][h]:.4f}"
                for h in sorted(r["curves"]))
            lines.append(f"(19) h-honeycomb-visibility: {r['verdict']} -- " + curves
                         + f"; V_min spread across h = {r['vmin_spread']:.4f} (bar <= {r['bar_spread']}, "
                         f"analytic V_min = {r['analytic_vmin']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(20)":
            curves = "; ".join(
                f"h={h}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][h]["square_curve"])
                + f", argmin={r['argmins'][h]}, V_min={r['v_mins'][h]:.4f}, return={r['returns'][h]:.4f}"
                for h in sorted(r["curves"]))
            lines.append(f"(20) h-square-visibility: {r['verdict']} -- " + curves
                         + f"; V_min spread across h = {r['vmin_spread']:.4f} (bar <= {r['bar_spread']}, "
                         f"analytic V_min = {r['analytic_vmin']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(21)":
            ratios = "; ".join(
                f"h={h}: T(h)/T(0) = {r['t_ratios'][h]:.6f} "
                f"(analytic {r['analytic_ratios'][h]:.6f}, "
                f"relative {r['relative_ratios'][h]:.4f})"
                for h in sorted(r["t_ratios"]))
            hc_fits = "; ".join(
                f"h={h}: slope {f['slope']:.4f} (expected {f['expected_slope']:.4f}), R^2 = {f['r2']:.4f}"
                for h, f in sorted(r["honeycomb_fits"].items()))
            sq_fits = "; ".join(
                f"h={h}: slope {f['slope']:.4f}, R^2 = {f['r2']:.4f}"
                for h, f in sorted(r["square_fits"].items()))
            lines.append(f"(21) h-transmission-scaling: {r['verdict']} -- "
                         f"T(straight, h=0) = {r['t_straight_h0']:.4f}; " + ratios
                         + f" (bar relative {r['bar_ratio']}); honeycomb slopes: "
                         + hc_fits + "; square slopes (replication): " + sq_fits
                         + f" (bars |slope - log(0.8)| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(22)":
            lines.append(f"(22) h-separation: {r['verdict']} -- position stays put: "
                         f"honeycomb argmins {r['honeycomb_argmins']}, square argmins {r['square_argmins']}; "
                         f"depth stays put: honeycomb V_min "
                         + ", ".join(f"{h}:{v:.4f}" for h, v in sorted(r["honeycomb_v_mins"].items()))
                         + f" (spread {r['honeycomb_vmin_spread']:.4f}), square V_min "
                         + ", ".join(f"{h}:{v:.4f}" for h, v in sorted(r["square_v_mins"].items()))
                         + f" (spread {r['square_vmin_spread']:.4f}); transmission falls: "
                         + ", ".join(f"h={h}: {v:.6f}" for h, v in sorted(r["t_ratios"].items()))
                         + f" (combination of claims {', '.join(r['combination_of'])}, not independent)")
        elif r["id"] == "(23)":
            curves = "; ".join(
                f"w={w}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][w]["honeycomb_curve"])
                + f", argmin={r['argmins'][w]}, V_min={r['v_mins'][w]:.4f}, return={r['returns'][w]:.4f}"
                for w in sorted(r["curves"]))
            lines.append(f"(23) w-honeycomb-visibility: {r['verdict']} -- " + curves
                         + f"; V_min spread across w = {r['vmin_spread']:.4f} (bar <= {r['bar_spread']}, "
                         f"analytic V_min = {r['analytic_vmin']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(24)":
            curves = "; ".join(
                f"w={w}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][w]["square_curve"])
                + f", argmin={r['argmins'][w]}, V_min={r['v_mins'][w]:.4f}, return={r['returns'][w]:.4f}"
                for w in sorted(r["curves"]))
            lines.append(f"(24) w-square-visibility: {r['verdict']} -- " + curves
                         + f"; V_min spread across w = {r['vmin_spread']:.4f} (bar <= {r['bar_spread']}, "
                         f"analytic V_min = {r['analytic_vmin']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(25)":
            ratios = "; ".join(
                f"w={w}: T(w)/T(0) = {r['t_ratios'][w]:.6f} "
                f"(analytic {r['analytic_ratios'][w]:.6f}, "
                f"relative {r['relative_ratios'][w]:.4f})"
                for w in sorted(r["t_ratios"]))
            hc_fits = "; ".join(
                f"w={w}: slope {f['slope']:.4f} (expected {f['expected_slope']:.4f}), R^2 = {f['r2']:.4f}"
                for w, f in sorted(r["honeycomb_fits"].items()))
            sq_fits = "; ".join(
                f"w={w}: slope {f['slope']:.4f}, R^2 = {f['r2']:.4f}"
                for w, f in sorted(r["square_fits"].items()))
            lines.append(f"(25) w-transmission-scaling: {r['verdict']} -- "
                         f"T(straight, w=0) = {r['t_straight_w0']:.4f}; " + ratios
                         + f" (bar relative {r['bar_ratio']}); honeycomb slopes: "
                         + hc_fits + "; square slopes (replication): " + sq_fits
                         + f" (bars |slope - log(0.8)| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(26)":
            lines.append(f"(26) w-separation: {r['verdict']} -- position stays put: "
                         f"honeycomb argmins {r['honeycomb_argmins']}, square argmins {r['square_argmins']}; "
                         f"depth: honeycomb V_min "
                         + ", ".join(f"{w}:{v:.4f}" for w, v in sorted(r["honeycomb_v_mins"].items()))
                         + f" (spread {r['honeycomb_vmin_spread']:.4f}), square V_min "
                         + ", ".join(f"{w}:{v:.4f}" for w, v in sorted(r["square_v_mins"].items()))
                         + f" (spread {r['square_vmin_spread']:.4f}); transmission falls: "
                         + ", ".join(f"w={w}: {v:.6f}" for w, v in sorted(r["t_ratios"].items()))
                         + f" (combination of claims {', '.join(r['combination_of'])}, not independent)")
        elif r["id"] == "(27)":
            curves = "; ".join(
                f"sigma={sigma}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][sigma]["honeycomb_curve"])
                + f", argmin={r['argmins'][sigma]}, V_min={r['v_mins'][sigma]:.4f}, return={r['returns'][sigma]:.4f}"
                for sigma in sorted(r["curves"]))
            lines.append(f"(27) sigma-honeycomb-visibility: {r['verdict']} -- " + curves
                         + f"; mean rise V_min(0.2)-V_min(0.025)={r['vmin_rise_020_0025']:.4f} "
                         f"(quadrature prediction {r['quad_rise']:.4f}, reported, not barred); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(28)":
            curves = "; ".join(
                f"sigma={sigma}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][sigma]["square_curve"])
                + f", argmin={r['argmins'][sigma]}, V_min={r['v_mins'][sigma]:.4f}, return={r['returns'][sigma]:.4f}"
                for sigma in sorted(r["curves"]))
            lines.append(f"(28) sigma-square-visibility: {r['verdict']} -- " + curves
                         + f"; mean rise V_min(0.2)-V_min(0.025)={r['vmin_rise_020_0025']:.4f} "
                         f"(quadrature prediction {r['quad_rise']:.4f}, reported, not barred); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(29)":
            lines.append(f"(29) sigma-spread-scaling: {r['verdict']} -- "
                         f"honeycomb sd(V_min) per sigma: "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_sds"].items()))
                         + f" (ordering: {r['ordering_ok']}); square sd(V_min) per sigma: "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_sds"].items()))
                         + f"; honeycomb ratios sd(0.2)/sd(0.05)={r['honeycomb_ratios']['r020_005']:.2f} "
                         f"(bar {r['bar_ratio_020_005']}), sd(0.1)/sd(0.025)={r['honeycomb_ratios']['r010_0025']:.2f} "
                         f"(bar {r['bar_ratio_010_0025']}), sd(0.2)/sd(0.025)={r['honeycomb_ratios']['r020_0025']:.2f} "
                         f"(bar {r['bar_ratio_020_0025']}); square ratios sd(0.2)/sd(0.05)={r['square_ratios']['r020_005']:.2f}, "
                         f"sd(0.1)/sd(0.025)={r['square_ratios']['r010_0025']:.2f}, "
                         f"sd(0.2)/sd(0.025)={r['square_ratios']['r020_0025']:.2f}")
        elif r["id"] == "(30)":
            ratios = "; ".join(
                f"sigma={sigma}: T(sigma)/0.5^8 = {r['t_ratios'][sigma]:.4f} "
                f"(bar {r['bar_ratio'][sigma]})"
                for sigma in sorted(r["t_ratios"]))
            hc_fits = "; ".join(
                f"sigma={sigma}: slope {f['slope']:.4f} (expected {f['expected_slope']:.4f}), R^2 = {f['r2']:.4f}"
                for sigma, f in sorted(r["honeycomb_fits"].items()))
            sq_fits = "; ".join(
                f"sigma={sigma}: slope {f['slope']:.4f}, R^2 = {f['r2']:.4f}"
                for sigma, f in sorted(r["square_fits"].items()))
            lines.append(f"(30) sigma-transmission: {r['verdict']} -- " + ratios
                         + "; honeycomb slopes: " + hc_fits
                         + "; square slopes (replication): " + sq_fits
                         + f" (bars |slope - log(0.8)| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(31)":
            lines.append(f"(31) sigma-separation: {r['verdict']} -- position stays put: "
                         f"honeycomb argmins {r['honeycomb_argmins']}, square argmins {r['square_argmins']}; "
                         f"depth: honeycomb V_min "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_v_mins"].items()))
                         + ", square V_min "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_v_mins"].items()))
                         + "; spread grows: honeycomb sd "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_sds"].items()))
                         + ", square sd "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_sds"].items()))
                         + "; transmission centred: "
                         + ", ".join(f"sigma={sigma}: {v:.4f}" for sigma, v in sorted(r["t_ratios"].items()))
                         + f" (combination of claims {', '.join(r['combination_of'])}, not independent)")
        elif r["id"] == "(32)":
            curves = "; ".join(
                f"sigma={sigma}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][sigma]["honeycomb_curve"])
                + f", argmin={r['argmins'][sigma]}, V_min={r['v_mins'][sigma]:.4f}, return={r['returns'][sigma]:.4f}"
                for sigma in sorted(r["curves"]))
            lines.append(f"(32) sigma20-honeycomb-lift (seeds 101-120): {r['verdict']} -- " + curves
                         + f"; mean rise V_min(0.2)-V_min(0.025)={r['vmin_rise_020_0025']:.4f} "
                         f"(bar {r['bar_rise']}, quadrature prediction {r['quad_rise']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(33)":
            curves = "; ".join(
                f"sigma={sigma}: curve "
                + ", ".join(f"{v:.3f}" for v in r["curves"][sigma]["square_curve"])
                + f", argmin={r['argmins'][sigma]}, V_min={r['v_mins'][sigma]:.4f}, return={r['returns'][sigma]:.4f}"
                for sigma in sorted(r["curves"]))
            lines.append(f"(33) sigma20-square-lift (seeds 101-120): {r['verdict']} -- " + curves
                         + f"; mean rise V_min(0.2)-V_min(0.025)={r['vmin_rise_020_0025']:.4f} "
                         f"(bar {r['bar_rise']}, quadrature prediction {r['quad_rise']:.4f}); "
                         f"return |V-1| <= {r['bar_return_tol']:.0e}")
        elif r["id"] == "(34)":
            lines.append(f"(34) sigma20-spread-scaling (seeds 101-120): {r['verdict']} -- "
                         f"honeycomb sd(V_min) per sigma: "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_sds"].items()))
                         + f" (ordering: {r['ordering_ok']}); square sd(V_min) per sigma: "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_sds"].items()))
                         + f"; honeycomb ratios sd(0.2)/sd(0.05)={r['honeycomb_ratios']['r020_005']:.2f} "
                         f"(bar {r['bar_ratio_020_005']}), sd(0.1)/sd(0.025)={r['honeycomb_ratios']['r010_0025']:.2f} "
                         f"(bar {r['bar_ratio_010_0025']}), sd(0.2)/sd(0.025)={r['honeycomb_ratios']['r020_0025']:.2f} "
                         f"(bar {r['bar_ratio_020_0025']}); square ratios sd(0.2)/sd(0.05)={r['square_ratios']['r020_005']:.2f}, "
                         f"sd(0.1)/sd(0.025)={r['square_ratios']['r010_0025']:.2f}, "
                         f"sd(0.2)/sd(0.025)={r['square_ratios']['r020_0025']:.2f}")
        elif r["id"] == "(35)":
            ratios = "; ".join(
                f"sigma={sigma}: T(sigma)/0.5^8 = {r['t_ratios'][sigma]:.4f} "
                f"(bar {r['bar_ratio'][sigma]})"
                for sigma in sorted(r["t_ratios"]))
            hc_fits = "; ".join(
                f"sigma={sigma}: slope {f['slope']:.4f} (expected {f['expected_slope']:.4f}), R^2 = {f['r2']:.4f}"
                for sigma, f in sorted(r["honeycomb_fits"].items()))
            sq_fits = "; ".join(
                f"sigma={sigma}: slope {f['slope']:.4f}, R^2 = {f['r2']:.4f}"
                for sigma, f in sorted(r["square_fits"].items()))
            lines.append(f"(35) sigma20-transmission (seeds 101-120): {r['verdict']} -- " + ratios
                         + "; honeycomb slopes: " + hc_fits
                         + "; square slopes (replication): " + sq_fits
                         + f" (bars |slope - log(0.8)| <= {r['bar_slope_tol']}, R^2 >= {r['bar_r2']})")
        elif r["id"] == "(36)":
            lines.append(f"(36) sigma20-separation (seeds 101-120): {r['verdict']} -- position stays put: "
                         f"honeycomb argmins {r['honeycomb_argmins']}, square argmins {r['square_argmins']}; "
                         f"mean rises: honeycomb {r['honeycomb_rises']:.4f}, square {r['square_rises']:.4f}; "
                         f"depth: honeycomb V_min "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_v_mins"].items()))
                         + ", square V_min "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_v_mins"].items()))
                         + "; spread grows: honeycomb sd "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["honeycomb_sds"].items()))
                         + ", square sd "
                         + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in sorted(r["square_sds"].items()))
                         + "; transmission centred: "
                         + ", ".join(f"sigma={sigma}: {v:.4f}" for sigma, v in sorted(r["t_ratios"].items()))
                         + f" (combination of claims {', '.join(r['combination_of'])}, not independent)")
    n_pass = sum(1 for r in results if r["verdict"] == "PASS")
    lines.append("")
    if repeat is not None:
        rv = repeat["visibility"]
        rd = repeat["decoherence"]
        lines.append("Second-seed repeat (seeds {43, 8, 1235, 2027, 2719}):")
        lines.append(f"  visibility: {rv['verdict']} -- gap "
                     f"{rv['gap']:.4f}, curve dm 0..5: "
                     + ", ".join(f"{v:.3f}" for v in rv["curve_dm0_to_5"]))
        lines.append(f"  decoherence: {rd['verdict']} -- mean V by sigma: "
                     + ", ".join(f"{s}:{v:.3f}" for s, v in
                                 zip(rd["sweep"]["sigmas"], rd["sweep"]["mean_v"])))
        rsv = repeat["square_visibility"]
        rsd = repeat["square_decoherence"]
        lines.append(f"  square-visibility: {rsv['verdict']} -- curve dm 0..4: "
                     + ", ".join(f"{v:.3f}" for v in rsv["curve_dm0_to_4"])
                     + f"; V(dm=2) = {rsv['v_dm2']:.4f}")
        lines.append(f"  square-decoherence: {rsd['verdict']} -- mean V by sigma: "
                     + ", ".join(f"{s}:{v:.3f}" for s, v in
                                 zip(rsd["sweep"]["sigmas"], rsd["sweep"]["mean_v"])))
        rth = repeat["tau_honeycomb_visibility"]
        rts = repeat["tau_square_visibility"]
        rtd = repeat["tau_decoherence"]
        lines.append(f"  tau-honeycomb-visibility: {rth['verdict']} -- V_min per tau: "
                     + ", ".join(f"{tau}:{v:.4f}" for tau, v in
                                 sorted(rth["v_mins"].items()))
                     + f"; argmins {rth['argmins']}")
        lines.append(f"  tau-square-visibility: {rts['verdict']} -- V_min per tau: "
                     + ", ".join(f"{tau}:{v:.4f}" for tau, v in
                                 sorted(rts["v_mins"].items()))
                     + f"; argmins {rts['argmins']}")
        lines.append(f"  tau-decoherence: {rtd['verdict']} -- mean V by sigma: "
                     + ", ".join(f"{s}:{v:.3f}" for s, v in
                                 zip(rtd["sweep"]["sigmas"], rtd["sweep"]["mean_v"])))
        rhh = repeat["h_honeycomb_visibility"]
        rhs = repeat["h_square_visibility"]
        rht = repeat["h_transmission"]
        lines.append(f"  h-honeycomb-visibility: {rhh['verdict']} -- V_min per h: "
                     + ", ".join(f"{h}:{v:.4f}" for h, v in
                                 sorted(rhh["v_mins"].items()))
                     + f"; argmins {rhh['argmins']}; spread {rhh['vmin_spread']:.4f}")
        lines.append(f"  h-square-visibility: {rhs['verdict']} -- V_min per h: "
                     + ", ".join(f"{h}:{v:.4f}" for h, v in
                                 sorted(rhs["v_mins"].items()))
                     + f"; argmins {rhs['argmins']}; spread {rhs['vmin_spread']:.4f}")
        lines.append(f"  h-transmission: {rht['verdict']} -- T(h)/T(0): "
                     + ", ".join(f"h={h}:{v:.6f}" for h, v in
                                 sorted(rht["t_ratios"].items()))
                     + "; relative: "
                     + ", ".join(f"h={h}:{v:.4f}" for h, v in
                                 sorted(rht["relative_ratios"].items())))
        rwh = repeat["w_honeycomb_visibility"]
        rws = repeat["w_square_visibility"]
        rwt = repeat["w_transmission"]
        lines.append(f"  w-honeycomb-visibility: {rwh['verdict']} -- V_min per w: "
                     + ", ".join(f"{w}:{v:.4f}" for w, v in
                                 sorted(rwh["v_mins"].items()))
                     + f"; argmins {rwh['argmins']}; spread {rwh['vmin_spread']:.4f}")
        lines.append(f"  w-square-visibility: {rws['verdict']} -- V_min per w: "
                     + ", ".join(f"{w}:{v:.4f}" for w, v in
                                 sorted(rws["v_mins"].items()))
                     + f"; argmins {rws['argmins']}; spread {rws['vmin_spread']:.4f}")
        lines.append(f"  w-transmission: {rwt['verdict']} -- T(w)/T(0): "
                     + ", ".join(f"w={w}:{v:.6f}" for w, v in
                                 sorted(rwt["t_ratios"].items()))
                     + "; relative: "
                     + ", ".join(f"w={w}:{v:.4f}" for w, v in
                                 sorted(rwt["relative_ratios"].items())))
        rsh = repeat["sigma_honeycomb_visibility"]
        rss = repeat["sigma_square_visibility"]
        rsp = repeat["sigma_spread"]
        rst = repeat["sigma_transmission"]
        lines.append(f"  sigma-honeycomb-visibility: {rsh['verdict']} -- V_min per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(rsh["v_mins"].items()))
                     + f"; argmins {rsh['argmins']}; rise {rsh['vmin_rise_020_0025']:.4f}")
        lines.append(f"  sigma-square-visibility: {rss['verdict']} -- V_min per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(rss["v_mins"].items()))
                     + f"; argmins {rss['argmins']}; rise {rss['vmin_rise_020_0025']:.4f}")
        lines.append(f"  sigma-spread: {rsp['verdict']} -- honeycomb sd per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(rsp["honeycomb_sds"].items()))
                     + "; square sd per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(rsp["square_sds"].items()))
                     + f"; ratios hc {rsp['honeycomb_ratios']}, sq {rsp['square_ratios']}")
        lines.append(f"  sigma-transmission: {rst['verdict']} -- T(sigma)/0.5^8: "
                     + ", ".join(f"sigma={sigma}:{v:.4f}" for sigma, v in
                                 sorted(rst["t_ratios"].items())))
    if repeat20 is not None:
        r2h = repeat20["sigma20_honeycomb_visibility"]
        r2s = repeat20["sigma20_square_visibility"]
        r2p = repeat20["sigma20_spread"]
        r2t = repeat20["sigma20_transmission"]
        lines.append("20-seed repeat (seeds 121-140):")
        lines.append(f"  sigma20-honeycomb-lift: {r2h['verdict']} -- V_min per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(r2h["v_mins"].items()))
                     + f"; argmins {r2h['argmins']}; rise {r2h['vmin_rise_020_0025']:.4f}")
        lines.append(f"  sigma20-square-lift: {r2s['verdict']} -- V_min per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(r2s["v_mins"].items()))
                     + f"; argmins {r2s['argmins']}; rise {r2s['vmin_rise_020_0025']:.4f}")
        lines.append(f"  sigma20-spread: {r2p['verdict']} -- honeycomb sd per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(r2p["honeycomb_sds"].items()))
                     + "; square sd per sigma: "
                     + ", ".join(f"{sigma}:{v:.4f}" for sigma, v in
                                 sorted(r2p["square_sds"].items()))
                     + f"; ratios hc {r2p['honeycomb_ratios']}, sq {r2p['square_ratios']}")
        lines.append(f"  sigma20-transmission: {r2t['verdict']} -- T(sigma)/0.5^8: "
                     + ", ".join(f"sigma={sigma}:{v:.4f}" for sigma, v in
                                 sorted(r2t["t_ratios"].items())))
        lines.append("")
    lines.append(f"{n_pass}/{len(results)} claims pass. Classical wave toy. "
                 "No claim about consciousness, Orch OR, or coherence in a "
                 "living brain.")
    return "\n".join(lines)
