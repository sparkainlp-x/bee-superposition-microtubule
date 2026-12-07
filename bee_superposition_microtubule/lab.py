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


def _mean_transmission(path, seeds=FROZEN_SEEDS, extra_turns: int = 0) -> float:
    """Mean transmission over the frozen seeds (one disorder draw per
    barrier link per seed)."""
    ts = [sp.transmission(path, HEIGHT, WIDTH, rng=random.Random(s),
                          extra_turns=extra_turns) for s in seeds]
    return float(sum(ts) / len(ts))


def _mean_visibility(paths, seeds=FROZEN_SEEDS) -> dict:
    """Mean visibility over the frozen seeds, with the per-seed range."""
    vs = [sp.superpose(paths, HEIGHT, WIDTH, rng=random.Random(s))["visibility"]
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


def claim_turn_cost(seeds=FROZEN_SEEDS) -> dict:
    """(2) Log transmission is linear in the number of 60-degree turns,
    slope = log(0.8)."""
    turns = list(range(0, STEPS))
    log_t = []
    for m in turns:
        path = hc.path_with_turns(STEPS, m)
        ts = [sp.transmission(path, HEIGHT, WIDTH, rng=random.Random(s))
              for s in seeds]
        log_t.append(sum(math.log(max(t, 1e-300)) for t in ts) / len(ts))
    slope, _, r2 = _linfit(turns, log_t)
    expected = math.log(sp.TAU_TURN)
    verdict = ("PASS" if abs(slope - expected) <= BAR_TURN_SLOPE_TOL
               and r2 >= BAR_TURN_R2 else "FAIL")
    return {"id": "(2)", "name": "turn-cost", "verdict": verdict,
            "slope": slope, "expected_slope": expected, "r2": r2,
            "log_t": log_t, "bar_slope_tol": BAR_TURN_SLOPE_TOL,
            "bar_r2": BAR_TURN_R2}


def _visibility_curve(seeds=FROZEN_SEEDS) -> list[float]:
    """Mean V of straight + path_with_turns(m), m = 0..5."""
    straight = hc.straight_path((1, 0), STEPS)
    return [_mean_visibility([straight, hc.path_with_turns(STEPS, m)], seeds)["mean"]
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


def _decoherence_means(sigmas=SIGMAS, seeds=FROZEN_SEEDS) -> dict:
    """Mean V of a straight + straight pair under per-link Gaussian
    phase noise, for each sigma. Each link adds delta ~ N(0, sigma);
    a path's phase noise is the sum over its 6 links; the two paths'
    noises are independent. One Random(seed) per (seed, sigma), so
    the same underlying draws are scaled by sigma (paired)."""
    a = sp.amplitude(hc.straight_path((1, 0), STEPS), HEIGHT, WIDTH)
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
                vs.append(sp.visibility([a * cmath.exp(1j * d1),
                                         a * cmath.exp(1j * d2)]))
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
    ]


def repeat_headline(seeds=SECOND_SEEDS) -> dict:
    """Repeat the headline sweeps (claims 3 and 4) on a second seed
    set, for mean and spread against the frozen-seed run."""
    return {"seeds": list(seeds),
            "visibility": claim_visibility(seeds),
            "decoherence": claim_decoherence(seeds)}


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
        lines.append("")
    lines.append(f"{n_pass}/{len(results)} claims pass. Classical wave toy. "
                 "No claim about consciousness, Orch OR, or coherence in a "
                 "living brain.")
    return "\n".join(lines)
