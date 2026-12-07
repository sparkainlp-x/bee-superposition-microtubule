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


def _mean_transmission(path, seeds=FROZEN_SEEDS, extra_turns: int = 0,
                       lattice=None, tau: float = sp.TAU_TURN) -> float:
    """Mean transmission over the frozen seeds (one disorder draw per
    barrier link per seed)."""
    ts = [sp.transmission(path, HEIGHT, WIDTH, rng=random.Random(s),
                          extra_turns=extra_turns, lattice=lattice, tau=tau)
          for s in seeds]
    return float(sum(ts) / len(ts))


def _mean_visibility(paths, seeds=FROZEN_SEEDS, lattice=None,
                     tau: float = sp.TAU_TURN) -> dict:
    """Mean visibility over the frozen seeds, with the per-seed range."""
    vs = [sp.superpose(paths, HEIGHT, WIDTH, rng=random.Random(s),
                       lattice=lattice, tau=tau)["visibility"]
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


def claim_turn_cost(seeds=FROZEN_SEEDS, tau: float = sp.TAU_TURN) -> dict:
    """(2) Log transmission is linear in the number of 60-degree turns,
    slope = log(tau). At the default tau = 0.8 this is the v0.1.0
    claim; v0.1.2 calls it with tau in {0.6, 0.8, 0.95}."""
    turns = list(range(0, STEPS))
    log_t = []
    for m in turns:
        path = hc.path_with_turns(STEPS, m)
        ts = [sp.transmission(path, HEIGHT, WIDTH, rng=random.Random(s),
                              tau=tau)
              for s in seeds]
        log_t.append(sum(math.log(max(t, 1e-300)) for t in ts) / len(ts))
    slope, _, r2 = _linfit(turns, log_t)
    expected = math.log(tau)
    verdict = ("PASS" if abs(slope - expected) <= BAR_TURN_SLOPE_TOL
               and r2 >= BAR_TURN_R2 else "FAIL")
    return {"id": "(2)", "name": "turn-cost", "verdict": verdict,
            "slope": slope, "expected_slope": expected, "r2": r2,
            "log_t": log_t, "bar_slope_tol": BAR_TURN_SLOPE_TOL,
            "bar_r2": BAR_TURN_R2, "tau": tau}


def _visibility_curve(seeds=FROZEN_SEEDS,
                      tau: float = sp.TAU_TURN) -> list[float]:
    """Mean V of straight + path_with_turns(m), m = 0..5."""
    straight = hc.straight_path((1, 0), STEPS)
    return [_mean_visibility([straight, hc.path_with_turns(STEPS, m)], seeds,
                             tau=tau)["mean"]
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
                           tau: float = sp.TAU_TURN) -> dict:
    """(9) Log transmission is linear in the number of 90-degree turns,
    slope = log(tau). Same law as claim (2); only the lattice changed.
    At the default tau = 0.8 this is the v0.1.1 claim; v0.1.2 calls
    it with tau in {0.6, 0.8, 0.95}."""
    turns = list(range(0, STEPS))
    log_t = []
    for m in turns:
        path = sq.path_with_turns(STEPS, m)
        ts = [sp.transmission(path, HEIGHT, WIDTH, rng=random.Random(s),
                              lattice=sq, tau=tau) for s in seeds]
        log_t.append(sum(math.log(max(t, 1e-300)) for t in ts) / len(ts))
    slope, _, r2 = _linfit(turns, log_t)
    expected = math.log(tau)
    verdict = ("PASS" if abs(slope - expected) <= BAR_SQ_TURN_SLOPE_TOL
               and r2 >= BAR_SQ_TURN_R2 else "FAIL")
    return {"id": "(9)", "name": "square-turn-cost", "verdict": verdict,
            "slope": slope, "expected_slope": expected, "r2": r2,
            "log_t": log_t, "bar_slope_tol": BAR_SQ_TURN_SLOPE_TOL,
            "bar_r2": BAR_SQ_TURN_R2, "tau": tau}


def _square_visibility_curve(seeds=FROZEN_SEEDS,
                             tau: float = sp.TAU_TURN) -> list[float]:
    """Mean V of straight + path_with_turns(m) on the square lattice,
    m = 0..4."""
    straight = sq.straight_path((1, 0), STEPS)
    return [_mean_visibility([straight, sq.path_with_turns(STEPS, m)],
                             seeds, lattice=sq, tau=tau)["mean"]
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
                          tau: float = sp.TAU_TURN) -> float:
    """Mean V of the honeycomb return: 7-step straight + 6-turn path
    (phase difference 2pi, so V = 1 regardless of magnitudes)."""
    return _mean_visibility(
        [hc.straight_path((1, 0), STEPS + 1),
         hc.path_with_turns(STEPS + 1, STEPS)], seeds, tau=tau)["mean"]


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


def evaluate_all(seeds=FROZEN_SEEDS) -> list[dict]:
    """Run every claim on the given seeds. Bars are frozen; verdicts
    are measured."""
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
    ]


def repeat_headline(seeds=SECOND_SEEDS) -> dict:
    """Repeat the headline sweeps (claims 3 and 4, and square claims
    10 and 12) on a second seed set, for mean and spread against the
    frozen-seed run. v0.1.2 also repeats the tau curves (claims 15
    and 16) and the tau decoherence spot check (claim 18)."""
    return {"seeds": list(seeds),
            "visibility": claim_visibility(seeds),
            "decoherence": claim_decoherence(seeds),
            "square_visibility": claim_square_visibility(seeds),
            "square_decoherence": claim_square_decoherence(seeds),
            "tau_honeycomb_visibility": claim_tau_honeycomb_visibility(seeds),
            "tau_square_visibility": claim_tau_square_visibility(seeds),
            "tau_decoherence": claim_tau_decoherence(seeds)}


def report(results: list[dict], repeat: dict | None = None) -> str:
    """The measured claims table, with the numbers."""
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
        lines.append("")
    lines.append(f"{n_pass}/{len(results)} claims pass. Classical wave toy. "
                 "No claim about consciousness, Orch OR, or coherence in a "
                 "living brain.")
    return "\n".join(lines)
