"""Module 2 (Avenue 1): 3D hard-tube Cantarella simple-clasp Monte Carlo (static volume & dynamic trajectories)."""

from __future__ import annotations

import ctypes
import math
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import integrate, optimize

from .analytical import kernel_delta_2021, nu_schiller, pd_schiller
from .geometry import get_lib, pairwise_distance_matrix_cpp


def build_straight_skew_crossing(
    delta: float, s_sep: float = 1.25, L_tube: float = 12.0, n_pts: int = 25
) -> Tuple[np.ndarray, np.ndarray]:
    """Two straight hard tubes of length L_tube at z = +/- s_sep/2 with acute angle delta."""
    u1 = np.array([math.cos(0.5 * delta), math.sin(0.5 * delta), 0.0])
    u2 = np.array([math.cos(0.5 * delta), -math.sin(0.5 * delta), 0.0])
    ts = np.linspace(-0.5 * L_tube, 0.5 * L_tube, n_pts)
    s1 = ts[:, None] * u1[None, :] + np.array([0.0, 0.0, +0.5 * s_sep])
    s2 = ts[:, None] * u2[None, :] + np.array([0.0, 0.0, -0.5 * s_sep])
    return s1, s2


def extract_curved_core_cutout(
    coords: np.ndarray, pair: Tuple[int, int] = (0, 1), half_window: int = 10
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Extract an equilibrated 3-strand electron core cutout from Module 1 centered and aligned in the
    local crossing frame (Strand a OVER at +z, Strand b UNDER at -z, acute bisector along +x).

    Returns (s1_local, s2_local, s3_local, delta, s_sep).
    """
    sa, sb = pair
    sc = 3 - sa - sb
    ca, cb, cc = coords[sa], coords[sb], coords[sc]
    D, S, T = pairwise_distance_matrix_cpp(ca, cb)
    ia, ib = divmod(int(np.argmin(D)), D.shape[1])
    sep = float(D[ia, ib])
    pa = ca[ia] + S[ia, ib] * (ca[ia + 1] - ca[ia])
    pb = cb[ib] + T[ia, ib] * (cb[ib + 1] - cb[ib])
    mid = 0.5 * (pa + pb)

    z_ax = pa - pb
    z_ax = z_ax / (np.linalg.norm(z_ax) + 1e-15)

    ta = ca[ia + 1] - ca[ia]
    tb = cb[ib + 1] - cb[ib]
    # Project tangents orthogonal to z_ax
    ta = ta - np.dot(ta, z_ax) * z_ax
    tb = tb - np.dot(tb, z_ax) * z_ax
    ta /= np.linalg.norm(ta) + 1e-15
    tb /= np.linalg.norm(tb) + 1e-15
    if float(np.dot(ta, tb)) < 0.0:
        tb = -tb
    delta = math.acos(max(-1.0, min(1.0, float(np.dot(ta, tb)))))

    x_ax = ta + tb
    x_ax /= np.linalg.norm(x_ax) + 1e-15
    y_ax = np.cross(z_ax, x_ax)
    y_ax /= np.linalg.norm(y_ax) + 1e-15
    R_mat = np.vstack([x_ax, y_ax, z_ax])  # rows = new basis

    # Cutout windows around crossing
    lo_a, hi_a = max(0, ia - half_window), min(len(ca), ia + half_window + 2)
    lo_b, hi_b = max(0, ib - half_window), min(len(cb), ib + half_window + 2)
    ic = int(np.argmin(np.linalg.norm(cc - mid[None, :], axis=1)))
    lo_c, hi_c = max(0, ic - half_window), min(len(cc), ic + half_window + 2)

    s1 = (ca[lo_a:hi_a] - mid[None, :]) @ R_mat.T
    s2 = (cb[lo_b:hi_b] - mid[None, :]) @ R_mat.T
    s3 = (cc[lo_c:hi_c] - mid[None, :]) @ R_mat.T
    return s1, s2, s3, delta, sep


def make_spherical_grid(n_beta: int = 32, n_gamma: int = 12) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Symmetric spherical grid over beta in [-pi, pi) (exact 90-deg rotational symmetry when n_beta % 4 == 0)
    and Gauss-Legendre nodes in sin(gamma) in [-1, 1] (exact spherical surface weights summing to 1).
    """
    assert n_beta % 4 == 0, "n_beta must be divisible by 4 for exact pi/2 rotational symmetry."
    # Midpoint grid on [-pi, pi) so beta -> beta + pi/2 is an exact permutation
    db = 2.0 * math.pi / n_beta
    beta_1d = -math.pi + (np.arange(n_beta) + 0.5) * db

    # Gauss-Legendre in u = sin(gamma) in [-1, 1] -> du = cos(gamma) dgamma
    u_nodes, u_weights = np.polynomial.legendre.leggauss(n_gamma)
    gamma_1d = np.arcsin(u_nodes)

    B, G = np.meshgrid(beta_1d, gamma_1d, indexing="ij")
    W = np.broadcast_to((db / (4.0 * math.pi)) * u_weights[None, :], B.shape).copy()
    return B.ravel(), G.ravel(), W.ravel()


def run_static_clasp_grid(
    s1: np.ndarray,
    s2: np.ndarray,
    delta: float,
    s3: np.ndarray | None = None,
    d: float = 1.0,
    R_gamma: float = 2.5,
    n_beta: int = 32,
    n_gamma: int = 12,
    n_samples_per_dir: int = 4000,
    base_seed: int = 777001,
) -> Dict[str, object]:
    """Method A: Run static hard-tube Cantarella simple-clasp steric volume MC over full (beta, gamma) sphere."""
    lib = get_lib()
    betas, gammas, weights = make_spherical_grid(n_beta=n_beta, n_gamma=n_gamma)
    n_grid = len(betas)

    s1_c = np.ascontiguousarray(s1, dtype=np.float64)
    s2_c = np.ascontiguousarray(s2, dtype=np.float64)
    if s3 is not None and len(s3) >= 2:
        s3_c = np.ascontiguousarray(s3, dtype=np.float64)
        n3 = s3_c.shape[0]
        s3_ptr = s3_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    else:
        n3 = 0
        s3_ptr = ctypes.POINTER(ctypes.c_double)()

    out_loc = np.zeros(n_grid, dtype=np.float64)
    out_sec_d = np.zeros(n_grid, dtype=np.float64)
    out_sec_i = np.zeros(n_grid, dtype=np.float64)
    out_sad_d = np.zeros(n_grid, dtype=np.float64)
    out_sad_i = np.zeros(n_grid, dtype=np.float64)

    dp = ctypes.POINTER(ctypes.c_double)
    lib.cpp_clasp_static_volume_grid(
        s1_c.ctypes.data_as(dp), s1_c.shape[0],
        s2_c.ctypes.data_as(dp), s2_c.shape[0],
        s3_ptr, n3,
        delta, d, R_gamma,
        betas.ctypes.data_as(dp), gammas.ctypes.data_as(dp), n_grid,
        n_samples_per_dir, ctypes.c_uint64(base_seed),
        out_loc.ctypes.data_as(dp),
        out_sec_d.ctypes.data_as(dp),
        out_sec_i.ctypes.data_as(dp),
        out_sad_d.ctypes.data_as(dp),
        out_sad_i.ctypes.data_as(dp),
    )

    # Spherical averages
    vol_sec_d = float(np.sum(weights * out_sec_d))
    vol_sec_i = float(np.sum(weights * out_sec_i))
    vol_sad_d = float(np.sum(weights * out_sad_d))
    vol_sad_i = float(np.sum(weights * out_sad_i))

    # Propagate binomial MC standard errors across independent grid cells
    se_sec_d = math.sqrt(float(np.sum((weights ** 2) * out_sec_d * (1.0 - out_sec_d) / n_samples_per_dir)))
    se_sec_i = math.sqrt(float(np.sum((weights ** 2) * out_sec_i * (1.0 - out_sec_i) / n_samples_per_dir)))
    se_sad_d = math.sqrt(float(np.sum((weights ** 2) * out_sad_d * (1.0 - out_sad_d) / n_samples_per_dir)))
    se_sad_i = math.sqrt(float(np.sum((weights ** 2) * out_sad_i * (1.0 - out_sad_i) / n_samples_per_dir)))

    r_sector = vol_sec_i / vol_sec_d if vol_sec_d > 0 else float("nan")
    se_r_sector = r_sector * math.hypot(se_sec_i / max(vol_sec_i, 1e-12), se_sec_d / max(vol_sec_d, 1e-12))

    r_saddle = vol_sad_i / vol_sad_d if vol_sad_d > 0 else float("nan")
    se_r_saddle = r_saddle * math.hypot(se_sad_i / max(vol_sad_i, 1e-12), se_sad_d / max(vol_sad_d, 1e-12))

    # Hemisphere check: forward acute wedge |beta| <= pi/2 - delta/2 vs opposite wedge |beta - pi| <= pi/2 - delta/2
    b_lim = 0.5 * math.pi - 0.5 * delta
    fwd_mask = np.abs(betas) <= b_lim
    opp_mask = np.abs(((betas + math.pi) % (2.0 * math.pi)) - math.pi) <= b_lim
    vol_fwd = float(np.sum(weights[fwd_mask] * out_loc[fwd_mask]))
    vol_opp = float(np.sum(weights[opp_mask] * out_loc[opp_mask]))

    return {
        "delta": delta,
        "R_gamma": R_gamma,
        "n_beta": n_beta,
        "n_gamma": n_gamma,
        "betas": betas.reshape(n_beta, n_gamma),
        "gammas": gammas.reshape(n_beta, n_gamma),
        "weights": weights.reshape(n_beta, n_gamma),
        "vol_local_grid": out_loc.reshape(n_beta, n_gamma),
        "vol_sector_d_grid": out_sec_d.reshape(n_beta, n_gamma),
        "vol_sector_i_grid": out_sec_i.reshape(n_beta, n_gamma),
        "vol_saddle_d_grid": out_sad_d.reshape(n_beta, n_gamma),
        "vol_saddle_i_grid": out_sad_i.reshape(n_beta, n_gamma),
        "vol_sector_d": vol_sec_d,
        "vol_sector_i": vol_sec_i,
        "ratio_sector": r_sector,
        "se_ratio_sector": se_r_sector,
        "vol_saddle_d": vol_sad_d,
        "vol_saddle_i": vol_sad_i,
        "ratio_saddle": r_saddle,
        "se_ratio_saddle": se_r_saddle,
        "vol_forward_wedge": vol_fwd,
        "vol_opposite_wedge": vol_opp,
    }


def run_dynamic_clasp_grid(
    delta: float,
    s_sep: float = 1.25,
    d: float = 1.0,
    R_gamma: float = 2.5,
    n_beta: int = 16,
    n_gamma: int = 8,
    n_trajs_per_dir: int = 64,
    n_steps: int = 80,
    base_seed: int = 888001,
) -> Dict[str, object]:
    """Method B: Overdamped hard-tube dynamic twist-transfer trajectory MC over symmetric (beta, gamma) grid."""
    lib = get_lib()
    betas, gammas, weights = make_spherical_grid(n_beta=n_beta, n_gamma=n_gamma)
    n_grid = len(betas)

    out_pd = np.zeros(n_grid, dtype=np.float64)
    out_pi = np.zeros(n_grid, dtype=np.float64)
    out_sd = np.zeros(n_grid, dtype=np.float64)
    out_si = np.zeros(n_grid, dtype=np.float64)
    out_el = np.zeros(n_grid, dtype=np.float64)

    dp = ctypes.POINTER(ctypes.c_double)
    lib.cpp_clasp_dynamic_trajectories(
        delta, s_sep, d, R_gamma,
        betas.ctypes.data_as(dp), gammas.ctypes.data_as(dp), n_grid,
        n_trajs_per_dir, n_steps, ctypes.c_uint64(base_seed),
        out_pd.ctypes.data_as(dp),
        out_pi.ctypes.data_as(dp),
        out_sd.ctypes.data_as(dp),
        out_si.ctypes.data_as(dp),
        out_el.ctypes.data_as(dp),
    )

    pd_avg = float(np.sum(weights * out_pd))
    pi_avg = float(np.sum(weights * out_pi))
    sd_avg = float(np.sum(weights * out_sd))
    si_avg = float(np.sum(weights * out_si))
    el_avg = float(np.sum(weights * out_el))

    se_pd = math.sqrt(float(np.sum((weights ** 2) * out_pd * (1.0 - out_pd) / n_trajs_per_dir)))
    se_pi = math.sqrt(float(np.sum((weights ** 2) * out_pi * (1.0 - out_pi) / n_trajs_per_dir)))
    se_sd = math.sqrt(float(np.sum((weights ** 2) * out_sd * (1.0 - out_sd) / n_trajs_per_dir)))
    se_si = math.sqrt(float(np.sum((weights ** 2) * out_si * (1.0 - out_si) / n_trajs_per_dir)))

    r_topo = pi_avg / pd_avg if pd_avg > 0 else float("nan")
    se_r_topo = r_topo * math.hypot(se_pi / max(pi_avg, 1e-12), se_pd / max(pd_avg, 1e-12))

    r_sec = si_avg / sd_avg if sd_avg > 0 else float("nan")
    se_r_sec = r_sec * math.hypot(se_si / max(si_avg, 1e-12), se_sd / max(sd_avg, 1e-12))

    return {
        "delta": delta,
        "s_sep": s_sep,
        "R_gamma": R_gamma,
        "pd_dyn": pd_avg,
        "pi_dyn": pi_avg,
        "p_elastic": el_avg,
        "ratio_topo": r_topo,
        "se_ratio_topo": se_r_topo,
        "p_sector_d": sd_avg,
        "p_sector_i": si_avg,
        "ratio_sector": r_sec,
        "se_ratio_sector": se_r_sec,
        "pd_grid": out_pd.reshape(n_beta, n_gamma),
        "pi_grid": out_pi.reshape(n_beta, n_gamma),
        "p_sector_d_grid": out_sd.reshape(n_beta, n_gamma),
        "p_sector_i_grid": out_si.reshape(n_beta, n_gamma),
        "betas": betas.reshape(n_beta, n_gamma),
        "gammas": gammas.reshape(n_beta, n_gamma),
    }


def integrate_empirical_clasp_alpha(
    deltas_grid: np.ndarray,
    ratios_delta: np.ndarray,
    empirical_deltas: np.ndarray | None = None,
) -> Dict[str, float]:
    """Substitute empirical R(delta) = p_i(delta)/p_d(delta) into Schiller's 2022 Eq. (8) integral
    under both analytic P(delta) = sin(delta) and Module 1's empirical P(delta).
    """
    d_grid = np.asarray(deltas_grid, dtype=np.float64)
    r_grid = np.asarray(ratios_delta, dtype=np.float64)

    def r_interp(d_val: np.ndarray | float) -> np.ndarray | float:
        return np.interp(d_val, d_grid, r_grid, left=r_grid[0], right=r_grid[-1])

    # Analytic P(delta) = sin(delta) on [0, pi/2]
    sa_sin, _ = integrate.quad(
        lambda d: max(0.0, 1.0 - float(r_interp(d))) * float(kernel_delta_2021(d)) * math.sin(d),
        0.0, 0.5 * math.pi, epsabs=1e-10, epsrel=1e-9,
    )
    out = {
        "sqrt_alpha_sin_delta": sa_sin,
        "inv_alpha_sin_delta": 1.0 / (sa_sin * sa_sin) if sa_sin > 1e-12 else float("inf"),
    }

    if empirical_deltas is not None and len(empirical_deltas) > 0:
        ed = np.asarray(empirical_deltas, dtype=np.float64)
        sa_emp = float(np.mean(np.maximum(0.0, 1.0 - r_interp(ed)) * kernel_delta_2021(ed)))
        out["sqrt_alpha_emp_delta"] = sa_emp
        out["inv_alpha_emp_delta"] = 1.0 / (sa_emp * sa_emp) if sa_emp > 1e-12 else float("inf")
    return out


def run_module2_suite(
    deltas_deg: Sequence[float] = (15.0, 30.0, 45.0, 60.0, 75.0, 90.0),
    s_seps: Sequence[float] = (1.05, 1.25, 1.5, 2.0),
    R_gammas: Sequence[float] = (1.5, 2.5, 4.0, 8.0),
    curved_snapshots: np.ndarray | None = None,
    emp_deltas_module1: np.ndarray | None = None,
    n_static_samples: int = 3200,
    n_dyn_trajs: int = 64,
    base_seed: int = 900001,
) -> Dict[str, object]:
    """Run the full Module 2 experiment suite:
    1. Delta sweep at baseline (s=1.25, R_gamma=2.5) with both Method A (static volume) and Method B (dynamic trajectories).
    2. Sensitivity sweeps over s/d and R_gamma/d at delta=45 deg and delta=90 deg.
    3. Curved 3-strand electron core cutouts from Module 1 snapshots (if provided).
    4. Fits of R(delta) vs constant 0.5 and tan^2(delta/2), plus coupled Module 1 + Module 2 alpha integrals.
    """
    deltas_rad = np.radians(deltas_deg)

    static_sweep = []
    dynamic_sweep = []
    for i, d_rad in enumerate(deltas_rad):
        s1, s2 = build_straight_skew_crossing(d_rad, s_sep=1.25)
        st_res = run_static_clasp_grid(
            s1, s2, delta=d_rad, d=1.0, R_gamma=2.5,
            n_beta=32, n_gamma=12, n_samples_per_dir=n_static_samples,
            base_seed=base_seed + 1000 * i,
        )
        static_sweep.append(st_res)

        dy_res = run_dynamic_clasp_grid(
            delta=d_rad, s_sep=1.25, d=1.0, R_gamma=2.5,
            n_beta=32, n_gamma=8, n_trajs_per_dir=n_dyn_trajs, n_steps=100,
            base_seed=base_seed + 50000 + 1000 * i,
        )
        dynamic_sweep.append(dy_res)

    # Sensitivity over separation s/d at delta = 45 deg and 90 deg
    sep_sweep = {}
    for s_val in s_seps:
        s1_45, s2_45 = build_straight_skew_crossing(math.radians(45.0), s_sep=s_val)
        r45 = run_static_clasp_grid(s1_45, s2_45, delta=math.radians(45.0), R_gamma=2.5,
                                    n_beta=24, n_gamma=10, n_samples_per_dir=max(1600, n_static_samples // 2),
                                    base_seed=base_seed + int(s_val * 1000))
        s1_90, s2_90 = build_straight_skew_crossing(math.radians(90.0), s_sep=s_val)
        r90 = run_static_clasp_grid(s1_90, s2_90, delta=math.radians(90.0), R_gamma=2.5,
                                    n_beta=24, n_gamma=10, n_samples_per_dir=max(1600, n_static_samples // 2),
                                    base_seed=base_seed + 20000 + int(s_val * 1000))
        sep_sweep[f"{s_val:.2f}"] = {
            "delta45_ratio_sector": r45["ratio_sector"],
            "delta45_se_sector": r45["se_ratio_sector"],
            "delta45_ratio_saddle": r45["ratio_saddle"],
            "delta90_ratio_sector": r90["ratio_sector"],
            "delta90_se_sector": r90["se_ratio_sector"],
            "delta90_ratio_saddle": r90["ratio_saddle"],
        }

    # Sensitivity over photon loop radius R_gamma/d at delta = 45 deg and 90 deg
    rgamma_sweep = {}
    for rg in R_gammas:
        s1_45, s2_45 = build_straight_skew_crossing(math.radians(45.0), s_sep=1.25)
        r45 = run_static_clasp_grid(s1_45, s2_45, delta=math.radians(45.0), R_gamma=rg,
                                    n_beta=24, n_gamma=10, n_samples_per_dir=max(1600, n_static_samples // 2),
                                    base_seed=base_seed + 30000 + int(rg * 100))
        s1_90, s2_90 = build_straight_skew_crossing(math.radians(90.0), s_sep=1.25)
        r90 = run_static_clasp_grid(s1_90, s2_90, delta=math.radians(90.0), R_gamma=rg,
                                    n_beta=24, n_gamma=10, n_samples_per_dir=max(1600, n_static_samples // 2),
                                    base_seed=base_seed + 40000 + int(rg * 100))
        rgamma_sweep[f"{rg:.1f}"] = {
            "delta45_ratio_sector": r45["ratio_sector"],
            "delta45_se_sector": r45["se_ratio_sector"],
            "delta45_ratio_saddle": r45["ratio_saddle"],
            "delta90_ratio_sector": r90["ratio_sector"],
            "delta90_se_sector": r90["se_ratio_sector"],
            "delta90_ratio_saddle": r90["ratio_saddle"],
        }

    # Curved 3-strand electron core cutouts from Module 1
    curved_results = []
    if curved_snapshots is not None and len(curved_snapshots) > 0:
        for idx, cfg in enumerate(curved_snapshots):
            s1_c, s2_c, s3_c, d_c, sep_c = extract_curved_core_cutout(cfg, pair=(idx % 3, (idx + 1) % 3))
            res_c = run_static_clasp_grid(
                s1_c, s2_c, delta=d_c, s3=s3_c, d=1.0, R_gamma=2.5,
                n_beta=24, n_gamma=10, n_samples_per_dir=max(1600, n_static_samples // 2),
                base_seed=base_seed + 70000 + 100 * idx,
            )
            curved_results.append({
                "delta_deg": math.degrees(d_c),
                "sep_d": sep_c,
                "ratio_sector": res_c["ratio_sector"],
                "se_ratio_sector": res_c["se_ratio_sector"],
                "ratio_saddle": res_c["ratio_saddle"],
                "se_ratio_saddle": res_c["se_ratio_saddle"],
            })

    # Fit R(delta) against constant 0.5 vs tan^2(delta/2) vs power law tan^p(delta/2)
    r_sec_arr = np.array([r["ratio_sector"] for r in static_sweep])
    r_sad_arr = np.array([r["ratio_saddle"] for r in static_sweep])
    r_dyn_sec_arr = np.array([r["ratio_sector"] for r in dynamic_sweep])
    r_dyn_topo_arr = np.array([r["ratio_topo"] for r in dynamic_sweep])
    tan2_ref = np.tan(0.5 * deltas_rad) ** 2

    rmse_sec_vs_const05 = float(np.sqrt(np.mean((r_sec_arr - 0.5) ** 2)))
    rmse_sec_vs_tan2 = float(np.sqrt(np.mean((r_sec_arr - tan2_ref) ** 2)))
    rmse_dyn_vs_const05 = float(np.sqrt(np.mean((r_dyn_sec_arr - 0.5) ** 2)))
    rmse_dyn_vs_tan2 = float(np.sqrt(np.mean((r_dyn_sec_arr - tan2_ref) ** 2)))

    # Coupled Module 1 + Module 2 alpha integration
    alpha_static_sector = integrate_empirical_clasp_alpha(deltas_rad, r_sec_arr, emp_deltas_module1)
    alpha_static_saddle = integrate_empirical_clasp_alpha(deltas_rad, r_sad_arr, emp_deltas_module1)
    alpha_dyn_sector = integrate_empirical_clasp_alpha(deltas_rad, r_dyn_sec_arr, emp_deltas_module1)
    alpha_dyn_topo = integrate_empirical_clasp_alpha(deltas_rad, r_dyn_topo_arr, emp_deltas_module1)

    return {
        "deltas_deg": list(deltas_deg),
        "deltas_rad": deltas_rad.tolist(),
        "static_sweep": static_sweep,
        "dynamic_sweep": dynamic_sweep,
        "sep_sweep": sep_sweep,
        "rgamma_sweep": rgamma_sweep,
        "curved_core_cutouts": curved_results,
        "fits": {
            "rmse_static_sector_vs_0.5": rmse_sec_vs_const05,
            "rmse_static_sector_vs_tan2": rmse_sec_vs_tan2,
            "rmse_dynamic_sector_vs_0.5": rmse_dyn_vs_const05,
            "rmse_dynamic_sector_vs_tan2": rmse_dyn_vs_tan2,
        },
        "integrated_alpha": {
            "static_sector": alpha_static_sector,
            "static_saddle": alpha_static_saddle,
            "dynamic_sector": alpha_dyn_sector,
            "dynamic_topo": alpha_dyn_topo,
        },
    }
