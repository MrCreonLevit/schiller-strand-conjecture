"""Constrained tight-tangle ropelength minimization (Phase 2) with exact topology verification."""

from __future__ import annotations

import ctypes
import math
import time
from typing import Dict, List, Sequence, Tuple

import numpy as np

from .geometry import get_lib
from .mcmc import default_shells
from .observables import (
    evaluate_2021_2022_from_deltas,
    evaluate_2026_from_angles,
    extract_core_crossings,
    extract_tether_angles,
)
from .tangles import SPECIES_INFO, init_tangle
from .topology import tangle_linking_and_writhe, verify_tangle_topology


def total_ropelength(coords: np.ndarray) -> float:
    """Total Euclidean arc length summed over all strands."""
    diffs = np.diff(coords, axis=1)
    return float(np.sum(np.linalg.norm(diffs, axis=-1)))


def endpoint_chord_sum(coords: np.ndarray) -> float:
    """Straight-line Euclidean chord sum between fixed endpoints (lower bound on ropelength)."""
    chords = coords[:, -1, :] - coords[:, 0, :]
    return float(np.sum(np.linalg.norm(chords, axis=-1)))


def tighten_tangle(
    coords: np.ndarray,
    cap_axes: np.ndarray,
    species: str,
    R: float = 10.0,
    d: float = 1.0,
    n_sweeps: int = 3500,
    step_init: float = 0.14,
    step_final: float = 2.0e-4,
    jitter_init: float = 0.015,
    seed: int = 20260201,
    record_interval: int = 20,
    verify_topology: bool = True,
) -> Dict[str, object]:
    """Minimize total ropelength of a strand tangle under hard-tube, curvature, and exact CCD constraints.

    Endpoints on S^2(R) remain strictly fixed; interior vertices contract under projected gradient
    descent with active hard-tube normal projection, tangential bond equalization, and swept-triangle
    CCD to guarantee zero strand passage.
    """
    t0 = time.perf_counter()
    lib = get_lib()

    c = np.ascontiguousarray(coords.copy(), dtype=np.float64)
    n_strands, N, _ = c.shape
    L_init = total_ropelength(c)
    L_chord = endpoint_chord_sum(c)

    # Compute tight-compatible bond bounds: allow bonds to shrink freely as slack pulls out,
    # while capping max_bond so discretization remains fine (~0.62*d) and curvature stays well resolved.
    b_min = 0.08 * d
    b_max = 0.65 * d
    r_min_curv = 0.50 * d

    n_rec = (n_sweeps // record_interval) if record_interval > 0 else 0
    L_hist = np.zeros(max(1, n_rec), dtype=np.float64)
    diag = np.zeros(4, dtype=np.float64)

    lib.cpp_tighten_tangle(
        c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_strands, N,
        d, r_min_curv, b_min, b_max, R,
        n_sweeps,
        step_init, step_final, jitter_init,
        ctypes.c_uint64(seed),
        record_interval,
        L_hist.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if n_rec > 0 else ctypes.POINTER(ctypes.c_double)(),
        diag.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )

    L_tight = float(diag[0])
    min_sep = float(diag[1])
    min_rcurv = float(diag[2])
    max_bond = float(diag[3])

    # Hard geometric invariants check
    if min_sep < d - 1e-4:
        raise AssertionError(f"Tightener violated hard-tube constraint on {species}: min_sep={min_sep:.6f} < {d}")
    if min_rcurv < r_min_curv - 1e-4:
        raise AssertionError(f"Tightener violated curvature constraint on {species}: min_rcurv={min_rcurv:.6f} < {r_min_curv}")

    poly, det = ({}, -1)
    if verify_topology:
        poly, det = verify_tangle_topology(c, R=R, species=species)

    cr = extract_core_crossings(c, d=d, secondary_cutoff=2.2)
    lw = tangle_linking_and_writhe(c, R=R, species=species)

    shells = default_shells(R, d=d)
    ang = extract_tether_angles(c, cap_axes=cap_axes, shells=shells, core_centroid=cr["core_centroid"])
    theta_cone = float(SPECIES_INFO.get(species, {}).get("cone_half_angle_rad", 0.25 * math.pi))
    tight_shells: Dict[str, Dict[str, float]] = {}
    for r_sh in shells:
        a_s = ang[float(r_sh)]
        tight_shells[f"{r_sh:.2f}"] = evaluate_2026_from_angles(
            a_s["vartheta"], a_s["phi"], a_s["polar"],
            a_s["vartheta_unwrap"], a_s["phi_unwrap"],
            theta_cone=theta_cone,
        )

    # Core geometric radius from tight crossing midpoints & vertices near contact (s < 1.5*d)
    mids = cr["primary_midpoints"]
    centroid = cr["core_centroid"]
    core_mid_radii = np.linalg.norm(mids - centroid[None, :], axis=1)
    # Also measure core extent via vertices that deviate > 0.25*d from their straight chord
    dev_radii: List[float] = []
    for s in range(n_strands):
        p0, p1 = c[s, 0], c[s, -1]
        u_dir = (p1 - p0) / (np.linalg.norm(p1 - p0) + 1e-15)
        rel = c[s] - p0[None, :]
        proj = (rel @ u_dir)[:, None] * u_dir[None, :]
        perp_dist = np.linalg.norm(rel - proj, axis=1)
        core_mask = perp_dist > 0.25 * d
        if np.any(core_mask):
            dev_radii.extend(np.linalg.norm(c[s, core_mask] - centroid[None, :], axis=1).tolist())

    est_2122_prim = evaluate_2021_2022_from_deltas(cr["primary_deltas"])
    est_2122_all = evaluate_2021_2022_from_deltas(cr["all_deltas"])

    elapsed = time.perf_counter() - t0
    return {
        "species": species,
        "R": float(R),
        "d": float(d),
        "N": int(N),
        "n_strands": int(n_strands),
        "n_sweeps": int(n_sweeps),
        "elapsed_sec": elapsed,
        "L_init": L_init,
        "L_tight": L_tight,
        "L_chord_bound": L_chord,
        "excess_ropelength_d": (L_tight - L_chord) / d,
        "ropelength_reduction_d": (L_init - L_tight) / d,
        "min_sep_d": min_sep / d,
        "min_rcurv_d": min_rcurv / d,
        "max_bond_d": max_bond / d,
        "alexander_det": int(det),
        "alexander_poly": {str(k): int(v) for k, v in poly.items()},
        "writhe": float(lw["writhe"]),
        "L_sum": float(lw["L_sum"]),
        "primary_deltas_rad": cr["primary_deltas"].tolist(),
        "primary_deltas_deg": np.degrees(cr["primary_deltas"]).tolist(),
        "primary_seps_d": (cr["primary_seps"] / d).tolist(),
        "primary_signs": cr["primary_signs"].tolist(),
        "all_deltas_rad": cr["all_deltas"].tolist(),
        "all_deltas_deg": np.degrees(cr["all_deltas"]).tolist(),
        "all_seps_d": (cr["all_seps"] / d).tolist(),
        "n_crossings_detected": int(len(cr["all_deltas"])),
        "mean_primary_delta_deg": float(np.degrees(np.mean(cr["primary_deltas"]))),
        "mean_all_delta_deg": float(np.degrees(np.mean(cr["all_deltas"]))),
        "mean_primary_sep_d": float(np.mean(cr["primary_seps"]) / d),
        "core_centroid": centroid.tolist(),
        "core_mid_radius_rms_d": float(np.sqrt(np.mean(core_mid_radii ** 2)) / d),
        "core_deviated_radius_max_d": float(max(dev_radii) / d) if dev_radii else 0.0,
        "est_2021_2022_primary": est_2122_prim,
        "est_2021_2022_all": est_2122_all,
        "shells": shells,
        "tight_tether_by_shell": tight_shells,
        "L_history": L_hist[:n_rec].tolist() if n_rec > 0 else [],
        "L_history_sweeps": [record_interval * (k + 1) for k in range(n_rec)],
        "coords_tight": c,
    }


def multi_start_tighten(
    species: str,
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    extra_starts: Sequence[np.ndarray] | None = None,
    cap_axes: np.ndarray | None = None,
    n_sweeps: int = 3500,
    base_seed: int = 20260301,
    record_interval: int = 20,
) -> Dict[str, object]:
    """Tighten a tangle from multiple independent starts (analytical init + optional MCMC snapshots).

    Verifies multi-start reproducibility (min/max/spread of final ropelength and tight crossing angles)
    and returns the global minimum-ropelength configuration together with per-start statistics.
    """
    init_cfg, init_caps = init_tangle(species=species, R=R, d=d, slack=slack)
    if cap_axes is None:
        cap_axes = init_caps

    starts: List[Tuple[str, np.ndarray]] = [("analytical_init", init_cfg)]
    if extra_starts:
        for idx, cfg in enumerate(extra_starts):
            starts.append((f"mcmc_start_{idx}", np.asarray(cfg, dtype=np.float64)))
    else:
        # Use 2 additional distinct annealing seeds from analytical_init if no MCMC snapshots provided
        starts.append(("analytical_jitter_1", init_cfg.copy()))
        starts.append(("analytical_jitter_2", init_cfg.copy()))

    runs: List[Dict[str, object]] = []
    for idx, (label, cfg) in enumerate(starts):
        jit = 0.012 if idx == 0 else 0.030
        res = tighten_tangle(
            cfg, cap_axes, species=species, R=R, d=d,
            n_sweeps=n_sweeps, step_init=0.14, step_final=2.0e-4,
            jitter_init=jit, seed=base_seed + 997 * idx,
            record_interval=record_interval, verify_topology=True,
        )
        res["start_label"] = label
        runs.append(res)

    Ls = [float(r["L_tight"]) for r in runs]
    best_idx = int(np.argmin(Ls))
    best = runs[best_idx]

    ex_list = [float(r["excess_ropelength_d"]) for r in runs]
    d_prim_list = [float(r["mean_primary_delta_deg"]) for r in runs]
    d_all_list = [float(r["mean_all_delta_deg"]) for r in runs]

    per_start_summary = []
    for r in runs:
        per_start_summary.append({
            "start_label": r["start_label"],
            "L_init": r["L_init"],
            "L_tight": r["L_tight"],
            "excess_ropelength_d": r["excess_ropelength_d"],
            "min_sep_d": r["min_sep_d"],
            "min_rcurv_d": r["min_rcurv_d"],
            "mean_primary_delta_deg": r["mean_primary_delta_deg"],
            "mean_all_delta_deg": r["mean_all_delta_deg"],
            "alexander_det": r["alexander_det"],
            "writhe": r["writhe"],
            "L_sum": r["L_sum"],
        })

    return {
        "best": best,
        "n_starts": len(runs),
        "best_start_label": best["start_label"],
        "L_tight_min": float(min(Ls)),
        "L_tight_max": float(max(Ls)),
        "L_tight_spread_d": float((max(Ls) - min(Ls)) / d),
        "excess_mean_d": float(np.mean(ex_list)),
        "excess_std_d": float(np.std(ex_list, ddof=1)) if len(ex_list) > 1 else 0.0,
        "mean_primary_delta_deg_across_starts": float(np.mean(d_prim_list)),
        "std_primary_delta_deg_across_starts": float(np.std(d_prim_list, ddof=1)) if len(d_prim_list) > 1 else 0.0,
        "mean_all_delta_deg_across_starts": float(np.mean(d_all_list)),
        "per_start": per_start_summary,
    }
