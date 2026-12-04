"""Observable extraction for Module 1 and Module 3: core crossings, tether cones, and alpha estimators."""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import stats

from .analytical import (
    de_vries_fixed_point,
    eval_2026_gaussian_cone,
    kernel_delta_2021,
    kernel_delta_2022,
)
from .geometry import pairwise_distance_matrix_cpp


def _local_orthonormal_frame(axis: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build deterministic right-handed orthonormal frame (e_axis, u_hat, v_hat) around unit vector axis."""
    e = np.asarray(axis, dtype=np.float64)
    e = e / np.linalg.norm(e)
    ref = np.array([0.0, 0.0, 1.0]) if abs(e[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(ref, e)
    u /= np.linalg.norm(u)
    v = np.cross(e, u)
    return e, u, v


def extract_core_crossings(coords: np.ndarray, d: float = 1.0, secondary_cutoff: float = 3.0) -> Dict[str, object]:
    """Extract primary (1 per strand pair) and secondary (local strict minima < secondary_cutoff*d) crossings.

    Supports both 2-strand (quarks: 1 pair) and 3-strand (leptons, W boson: 3 pairs) tangles.

    Returns dict with:
      primary_deltas: ndarray shape (n_pairs,) acute angles in [0, pi/2]
      primary_seps:   ndarray shape (n_pairs,) shortest separations s >= d
      primary_signs:  ndarray shape (n_pairs,) 3D crossing chirality signs in {-1, +1}
      primary_midpoints: ndarray shape (n_pairs, 3)
      core_centroid:  ndarray shape (3,)
      n_secondary:    int count of additional local strict minima with s < secondary_cutoff * d
      all_deltas:     ndarray of all primary + secondary deltas
      all_seps:       ndarray of all primary + secondary separations
      all_signs:      ndarray of all primary + secondary signs
    """
    n_strands = coords.shape[0]
    if n_strands == 3:
        pairs = [(0, 1), (1, 2), (2, 0)]
    elif n_strands == 2:
        pairs = [(0, 1)]
    else:
        pairs = [(i, j) for i in range(n_strands) for j in range(i + 1, n_strands)]
    n_pairs = len(pairs)

    prim_deltas = np.empty(n_pairs, dtype=np.float64)
    prim_seps = np.empty(n_pairs, dtype=np.float64)
    prim_signs = np.empty(n_pairs, dtype=np.int8)
    prim_mids = np.empty((n_pairs, 3), dtype=np.float64)

    sec_deltas: List[float] = []
    sec_seps: List[float] = []
    sec_signs: List[int] = []
    sec_mids: List[np.ndarray] = []

    for idx, (sa, sb) in enumerate(pairs):
        ca = coords[sa]
        cb = coords[sb]
        D, S, T = pairwise_distance_matrix_cpp(ca, cb)
        ma, mb = D.shape

        # Global minimum for primary crossing
        flat_min = int(np.argmin(D))
        ia, ib = divmod(flat_min, mb)

        def crossing_props(i: int, j: int) -> Tuple[float, float, int, np.ndarray]:
            sep = float(D[i, j])
            s_p = float(S[i, j])
            t_p = float(T[i, j])
            ea = ca[i + 1] - ca[i]
            eb = cb[j + 1] - cb[j]
            ta = ea / (np.linalg.norm(ea) + 1e-15)
            tb = eb / (np.linalg.norm(eb) + 1e-15)
            cos_d = min(1.0, max(0.0, abs(float(np.dot(ta, tb)))))
            delta = math.acos(cos_d)
            pa = ca[i] + s_p * ea
            pb = cb[j] + t_p * eb
            triple = float(np.dot(np.cross(ta, tb), pa - pb))
            sgn = 1 if triple >= 0.0 else -1
            mid = 0.5 * (pa + pb)
            return delta, sep, sgn, mid

        delta, sep, sgn, mid = crossing_props(ia, ib)
        prim_deltas[idx] = delta
        prim_seps[idx] = sep
        prim_signs[idx] = sgn
        prim_mids[idx] = mid

        # Secondary local minima separated by at least 4 segments from global min and with D < secondary_cutoff * d
        thresh = secondary_cutoff * d
        if np.any(D < thresh):
            padded = np.pad(D, 1, mode="constant", constant_values=1e30)
            is_min = (
                (D < thresh)
                & (D <= padded[:-2, :-2]) & (D <= padded[:-2, 1:-1]) & (D <= padded[:-2, 2:])
                & (D <= padded[1:-1, :-2]) & (D <= padded[1:-1, 2:])
                & (D <= padded[2:, :-2]) & (D <= padded[2:, 1:-1]) & (D <= padded[2:, 2:])
            )
            min_coords = np.argwhere(is_min)
            # Greedy deduplication by ascending distance so flat valleys don't double-count
            order = np.argsort([D[mi, mj] for mi, mj in min_coords])
            accepted = [(ia, ib)]
            for ord_k in order:
                mi, mj = int(min_coords[ord_k][0]), int(min_coords[ord_k][1])
                if any(abs(mi - ai) <= 3 and abs(mj - aj) <= 3 for (ai, aj) in accepted):
                    continue
                accepted.append((mi, mj))
                d_sec, s_sec, sgn_sec, m_sec = crossing_props(mi, mj)
                sec_deltas.append(d_sec)
                sec_seps.append(s_sec)
                sec_signs.append(sgn_sec)
                sec_mids.append(m_sec)

    # For 2-strand multi-crossing tangles (e.g. u quark), include the closest secondary crossing in core centroid if present
    if n_strands == 2 and sec_mids:
        all_mids = np.vstack([prim_mids, np.array(sec_mids, dtype=np.float64)])
        core_centroid = np.mean(all_mids, axis=0)
    else:
        core_centroid = np.mean(prim_mids, axis=0)
    return {
        "primary_deltas": prim_deltas,
        "primary_seps": prim_seps,
        "primary_signs": prim_signs,
        "primary_midpoints": prim_mids,
        "core_centroid": core_centroid,
        "n_secondary": len(sec_deltas),
        "all_deltas": np.concatenate([prim_deltas, np.array(sec_deltas, dtype=np.float64)]) if sec_deltas else prim_deltas,
        "all_seps": np.concatenate([prim_seps, np.array(sec_seps, dtype=np.float64)]) if sec_seps else prim_seps,
        "all_signs": np.concatenate([prim_signs, np.array(sec_signs, dtype=np.int8)]) if sec_signs else prim_signs,
    }


def _first_outward_sphere_intersection(
    branch_pts: np.ndarray, center: np.ndarray, r_shell: float
) -> Tuple[np.ndarray, int]:
    """Find first outward intersection of polyline branch_pts (ordered from core to endpoint)
    with sphere ||x - center|| = r_shell. Returns (intersection_point, seg_index).
    """
    rel = branch_pts - center[None, :]
    radii = np.linalg.norm(rel, axis=1)
    # Find first index where radius >= r_shell
    outside = np.where(radii >= r_shell)[0]
    if len(outside) == 0:
        return branch_pts[-1].copy(), len(branch_pts) - 1
    k = int(outside[0])
    if k == 0:
        # Already outside shell at start of branch -> project radially onto shell
        u = rel[0] / (radii[0] + 1e-15)
        return center + r_shell * u, 0

    # Exact quadratic intersection on segment [k-1, k]
    p0 = rel[k - 1]
    dp = rel[k] - p0
    a = float(np.dot(dp, dp))
    b = 2.0 * float(np.dot(p0, dp))
    c = float(np.dot(p0, p0)) - r_shell * r_shell
    disc = max(0.0, b * b - 4.0 * a * c)
    t = (-b + math.sqrt(disc)) / (2.0 * a) if a > 1e-18 else 1.0
    t = max(0.0, min(1.0, t))
    return branch_pts[k - 1] + t * (branch_pts[k] - branch_pts[k - 1]), k


def extract_tether_angles(
    coords: np.ndarray,
    cap_axes: np.ndarray,
    shells: Sequence[float],
    core_centroid: np.ndarray | None = None,
) -> Dict[float, Dict[str, np.ndarray]]:
    """Extract 2*n_strands tether angular deviations (vartheta, phi, polar, unwrapped) at multiple concentric shells.

    Supports both 2-strand (4 tethers: quarks) and 3-strand (6 tethers: leptons, W boson) tangles.

    Parameters
    ----------
    coords : ndarray, shape (n_strands, N, 3)
    cap_axes : ndarray, shape (n_strands, 2, 3)
        Equilibrium axis unit vectors for each of the 2*n_strands tether branches.
    shells : sequence of float
        Concentric radii r_shell centered at core_centroid.
    core_centroid : ndarray, shape (3,), optional
        Defaults to origin if None.

    Returns
    -------
    dict mapping r_shell -> {
        "vartheta": shape (2*n_strands,),
        "phi": shape (2*n_strands,),
        "polar": shape (2*n_strands,),
        "vartheta_unwrap": shape (2*n_strands,),
        "phi_unwrap": shape (2*n_strands,),
    }
    """
    if core_centroid is None:
        core_centroid = np.zeros(3, dtype=np.float64)

    n_strands, N, _ = coords.shape
    n_tethers = 2 * n_strands

    # Build 2*n_strands outward branches starting from the vertex on each strand closest to core_centroid
    branches: List[Tuple[np.ndarray, np.ndarray]] = []
    for s in range(n_strands):
        dists = np.linalg.norm(coords[s] - core_centroid[None, :], axis=1)
        i_core = int(np.argmin(dists))
        # Clamp i_core away from extreme endpoints so both branches are non-empty
        i_core = max(1, min(N - 2, i_core))
        branch_0 = coords[s, i_core::-1]  # outward toward endpoint 0
        branch_1 = coords[s, i_core:]     # outward toward endpoint N-1
        branches.append((branch_0, cap_axes[s, 0]))
        branches.append((branch_1, cap_axes[s, 1]))

    frames = [_local_orthonormal_frame(ax) for (_, ax) in branches]
    results: Dict[float, Dict[str, np.ndarray]] = {}

    for r_sh in shells:
        vt = np.empty(n_tethers, dtype=np.float64)
        ph = np.empty(n_tethers, dtype=np.float64)
        pol = np.empty(n_tethers, dtype=np.float64)
        vt_unw = np.empty(n_tethers, dtype=np.float64)
        ph_unw = np.empty(n_tethers, dtype=np.float64)

        for m, ((b_pts, _), (e_ax, u_ax, v_ax)) in enumerate(zip(branches, frames)):
            q, k_hit = _first_outward_sphere_intersection(b_pts, core_centroid, r_sh)
            rel = q - core_centroid
            rn = float(np.linalg.norm(rel)) + 1e-15
            x_e = float(np.dot(rel, e_ax))
            x_u = float(np.dot(rel, u_ax))
            x_v = float(np.dot(rel, v_ax))

            # Option A: exact longitude/latitude around cone axis e_ax (Kauffman-Schiller Fig. 44)
            vt[m] = math.atan2(x_u, x_e)
            ph[m] = math.atan2(x_v, math.hypot(x_e, x_u))
            pol[m] = math.acos(max(-1.0, min(1.0, x_e / rn)))

            # Option B: unwrapped cumulative angle along tether from core to r_shell
            sub_pts = np.vstack([b_pts[:k_hit], q[None, :]]) if k_hit > 0 else q[None, :]
            sub_rel = sub_pts - core_centroid[None, :]
            sub_norms = np.linalg.norm(sub_rel, axis=1)
            valid = sub_norms > 0.25
            if np.sum(valid) >= 2:
                sr = sub_rel[valid]
                se = sr @ e_ax
                su = sr @ u_ax
                sv = sr @ v_ax
                vts = np.arctan2(su, se)
                phs = np.arctan2(sv, np.hypot(se, su))
                vt_unw[m] = float(np.unwrap(vts)[-1])
                ph_unw[m] = float(np.unwrap(phs)[-1])
            else:
                vt_unw[m] = vt[m]
                ph_unw[m] = ph[m]

        results[float(r_sh)] = {
            "vartheta": vt,
            "phi": ph,
            "polar": pol,
            "vartheta_unwrap": vt_unw,
            "phi_unwrap": ph_unw,
        }

    return results


def evaluate_2021_2022_from_deltas(deltas: np.ndarray) -> Dict[str, float]:
    """Evaluate 2021/2022 alpha estimators directly on an empirical crossing-angle array."""
    sa_2021 = float(np.mean(kernel_delta_2021(deltas)))
    sa_2022 = float(np.mean(kernel_delta_2022(deltas, ratio_pi_pd=0.5)))
    sa_2022_rad = sa_2022 * (math.pi / 2.0)
    return {
        "sqrt_alpha_2021": sa_2021,
        "inv_alpha_2021": 1.0 / (sa_2021 * sa_2021) if sa_2021 > 0 else float("inf"),
        "sqrt_alpha_2022": sa_2022,
        "inv_alpha_2022": 1.0 / (sa_2022 * sa_2022) if sa_2022 > 0 else float("inf"),
        "sqrt_alpha_2022_radian": sa_2022_rad,
        "inv_alpha_2022_radian": 1.0 / (sa_2022_rad * sa_2022_rad) if sa_2022_rad > 0 else float("inf"),
    }


def evaluate_2026_from_angles(
    vartheta: np.ndarray,
    phi: np.ndarray,
    polar: np.ndarray,
    vartheta_unwrap: np.ndarray | None = None,
    phi_unwrap: np.ndarray | None = None,
    theta_cone: float = 0.25 * math.pi,
) -> Dict[str, float]:
    """Evaluate all 2026 Kauffman-Schiller cone estimators directly on empirical (vartheta, phi) samples.

    Also computes geometry-rescaled cone projection cos(k * vartheta) * cos(k * phi) where
    k = pi / (2 * theta_cone) (so k = 2 for cubic 45 deg cones, k = 1.644 for tetrahedral 54.736 deg cones).
    """
    vt = np.asarray(vartheta, dtype=np.float64)
    ph = np.asarray(phi, dtype=np.float64)
    pol = np.asarray(polar, dtype=np.float64)

    c2_vt = np.cos(2.0 * vt)
    c2_ph = np.cos(2.0 * ph)

    # 1. Signed unbounded (Eq. 31, literal k = 2)
    p_signed = float(np.mean(c2_vt * c2_ph))
    a0_signed = p_signed * p_signed
    inv_a0_signed = 1.0 / a0_signed if a0_signed > 1e-15 else float("inf")

    # 2. Truncated to physical cubic kissing cone |vartheta| <= pi/4, |phi| <= pi/4
    in_cone = (np.abs(vt) <= 0.25 * math.pi) & (np.abs(ph) <= 0.25 * math.pi)
    p_trunc = float(np.mean(np.where(in_cone, c2_vt * c2_ph, 0.0)))
    a0_trunc = p_trunc * p_trunc
    inv_a0_trunc = 1.0 / a0_trunc if a0_trunc > 1e-15 else float("inf")

    # 3. Clamped non-negative max(0, cos 2*vt) * max(0, cos 2*ph)
    p_clamp = float(np.mean(np.maximum(0.0, c2_vt) * np.maximum(0.0, c2_ph)))
    a0_clamp = p_clamp * p_clamp
    inv_a0_clamp = 1.0 / a0_clamp if a0_clamp > 1e-15 else float("inf")

    # 4. Geometry-rescaled kissing cone (k_cone = pi / (2 * theta_cone))
    k_cone = 0.5 * math.pi / theta_cone
    in_rescaled = (np.abs(vt) <= theta_cone) & (np.abs(ph) <= theta_cone)
    ck_vt = np.cos(k_cone * vt)
    ck_ph = np.cos(k_cone * ph)
    p_rescaled_signed = float(np.mean(ck_vt * ck_ph))
    a0_rescaled_signed = p_rescaled_signed * p_rescaled_signed
    inv_a0_rescaled_signed = 1.0 / a0_rescaled_signed if a0_rescaled_signed > 1e-15 else float("inf")
    p_rescaled_trunc = float(np.mean(np.where(in_rescaled, ck_vt * ck_ph, 0.0)))
    a0_rescaled_trunc = p_rescaled_trunc * p_rescaled_trunc
    inv_a0_rescaled_trunc = 1.0 / a0_rescaled_trunc if a0_rescaled_trunc > 1e-15 else float("inf")

    # Variances & Gaussianity
    var_vt = float(np.var(vt, ddof=1))
    var_ph = float(np.var(ph, ddof=1))
    sigma2_eff = 0.5 * float(np.mean(pol * pol))
    sigma2_iso_2d = 0.5 * (var_vt + var_ph)
    kurt_vt = float(stats.kurtosis(vt, fisher=True))
    kurt_ph = float(stats.kurtosis(ph, fisher=True))

    frac_out_box = float(np.mean(~in_cone))
    frac_out_polar = float(np.mean(pol > 0.25 * math.pi))

    # Gaussian plug-in exp(-8 * sigma_eff^2) and de Vries resummed fixed point
    a0_gauss_plugin = math.exp(-8.0 * sigma2_eff)
    inv_a0_gauss_plugin = 1.0 / a0_gauss_plugin
    a0_rescaled_gauss = math.exp(-2.0 * (k_cone ** 2) * sigma2_eff)
    inv_a0_rescaled_gauss = 1.0 / a0_rescaled_gauss
    _, inv_a_resum_signed = de_vries_fixed_point(a0_signed) if a0_signed < 0.15 else (float("nan"), float("nan"))
    _, inv_a_resum_gauss = de_vries_fixed_point(a0_gauss_plugin) if a0_gauss_plugin < 0.15 else (float("nan"), float("nan"))

    out = {
        "p_signed": p_signed,
        "inv_alpha0_signed": inv_a0_signed,
        "p_trunc": p_trunc,
        "inv_alpha0_trunc": inv_a0_trunc,
        "p_clamp": p_clamp,
        "inv_alpha0_clamp": inv_a0_clamp,
        "theta_cone_deg": math.degrees(theta_cone),
        "k_cone": k_cone,
        "p_rescaled_signed": p_rescaled_signed,
        "inv_alpha0_rescaled_signed": inv_a0_rescaled_signed,
        "p_rescaled_trunc": p_rescaled_trunc,
        "inv_alpha0_rescaled_trunc": inv_a0_rescaled_trunc,
        "inv_alpha0_rescaled_gauss": inv_a0_rescaled_gauss,
        "sigma2_vartheta": var_vt,
        "sigma2_phi": var_ph,
        "sigma2_iso_2d": sigma2_iso_2d,
        "sigma2_eff_polar": sigma2_eff,
        "sigma_eff_deg": math.degrees(math.sqrt(max(0.0, sigma2_eff))),
        "kurtosis_vartheta": kurt_vt,
        "kurtosis_phi": kurt_ph,
        "frac_outside_box_pi4": frac_out_box,
        "frac_outside_polar_pi4": frac_out_polar,
        "inv_alpha0_gauss_plugin": inv_a0_gauss_plugin,
        "inv_alpha_resum_signed": inv_a_resum_signed,
        "inv_alpha_resum_gauss": inv_a_resum_gauss,
    }

    if vartheta_unwrap is not None and phi_unwrap is not None:
        vu = np.asarray(vartheta_unwrap, dtype=np.float64)
        pu = np.asarray(phi_unwrap, dtype=np.float64)
        out["sigma2_unwrap"] = 0.5 * (float(np.var(vu, ddof=1)) + float(np.var(pu, ddof=1)))
        out["frac_wrapped_gt_pi"] = float(np.mean((np.abs(vu) > math.pi) | (np.abs(pu) > math.pi)))
    return out


def delta_vs_sin_metrics(deltas: np.ndarray) -> Dict[str, float]:
    """Compare empirical P(delta) on [0, pi/2] against Schiller's analytical P(delta) = sin(delta)."""
    d_arr = np.asarray(deltas, dtype=np.float64)
    # CDF of P(delta) = sin(delta) on [0, pi/2] is F(x) = 1 - cos(x)
    ks_res = stats.kstest(d_arr, lambda x: 1.0 - np.cos(np.clip(x, 0.0, 0.5 * math.pi)))
    # Wasserstein-1 distance via quantile comparison against exact inverse CDF arccos(1 - u)
    u = (np.arange(len(d_arr)) + 0.5) / len(d_arr)
    ref_quantiles = np.arccos(1.0 - u)
    w1 = float(np.mean(np.abs(np.sort(d_arr) - ref_quantiles)))
    return {
        "mean_delta_rad": float(np.mean(d_arr)),
        "mean_delta_deg": math.degrees(float(np.mean(d_arr))),
        "std_delta_rad": float(np.std(d_arr, ddof=1)),
        "std_delta_deg": math.degrees(float(np.std(d_arr, ddof=1))),
        "ks_stat_vs_sin": float(ks_res.statistic),
        "ks_pvalue_vs_sin": float(ks_res.pvalue),
        "wasserstein1_rad": w1,
    }


def extract_snapshot_timeseries(
    samples: np.ndarray,
    R: float,
    d: float,
    cap_axes: np.ndarray,
    shells: Sequence[float],
) -> Dict[str, np.ndarray]:
    """Extract per-snapshot observables from samples of shape (M, n_samp, n_strands, N, 3)."""
    M, n_samp, n_strands = samples.shape[:3]
    n_pairs = n_strands * (n_strands - 1) // 2
    n_tethers = 2 * n_strands
    n_shells = len(shells)

    deltas = np.empty((M, n_samp, n_pairs), dtype=np.float64)
    seps = np.empty((M, n_samp, n_pairs), dtype=np.float64)
    signs = np.empty((M, n_samp, n_pairs), dtype=np.int8)
    n_sec = np.empty((M, n_samp), dtype=np.int32)
    centroids = np.empty((M, n_samp, 3), dtype=np.float64)

    vt = np.empty((M, n_samp, n_shells, n_tethers), dtype=np.float64)
    ph = np.empty((M, n_samp, n_shells, n_tethers), dtype=np.float64)
    pol = np.empty((M, n_samp, n_shells, n_tethers), dtype=np.float64)
    vt_u = np.empty((M, n_samp, n_shells, n_tethers), dtype=np.float64)
    ph_u = np.empty((M, n_samp, n_shells, n_tethers), dtype=np.float64)

    all_deltas_list: List[np.ndarray] = []
    all_seps_list: List[np.ndarray] = []
    for c in range(M):
        for t in range(n_samp):
            cfg = samples[c, t]
            cr = extract_core_crossings(cfg, d=d)
            deltas[c, t] = cr["primary_deltas"]
            seps[c, t] = cr["primary_seps"]
            signs[c, t] = cr["primary_signs"]
            n_sec[c, t] = cr["n_secondary"]
            centroids[c, t] = cr["core_centroid"]
            all_deltas_list.append(cr["all_deltas"])
            all_seps_list.append(cr["all_seps"])

            ang = extract_tether_angles(cfg, cap_axes=cap_axes, shells=shells, core_centroid=cr["core_centroid"])
            for si, r_sh in enumerate(shells):
                a_s = ang[float(r_sh)]
                vt[c, t, si] = a_s["vartheta"]
                ph[c, t, si] = a_s["phi"]
                pol[c, t, si] = a_s["polar"]
                vt_u[c, t, si] = a_s["vartheta_unwrap"]
                ph_u[c, t, si] = a_s["phi_unwrap"]

    return {
        "deltas": deltas,
        "seps": seps,
        "signs": signs,
        "all_deltas": np.concatenate(all_deltas_list) if all_deltas_list else deltas.reshape(-1),
        "all_seps": np.concatenate(all_seps_list) if all_seps_list else seps.reshape(-1),
        "n_secondary": n_sec,
        "centroids": centroids,
        "shells": np.array(shells, dtype=np.float64),
        "vartheta": vt,
        "phi": ph,
        "polar": pol,
        "vartheta_unwrap": vt_u,
        "phi_unwrap": ph_u,
    }
