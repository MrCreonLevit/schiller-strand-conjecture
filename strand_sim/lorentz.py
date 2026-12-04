"""Module 3 (Avenue 5): Lorentz-boosted running test (kinematic contraction + oblate re-equilibration)."""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy import optimize

from .analytical import (
    de_vries_fixed_point,
    qed_1loop_delta_alpha_inv_asymptotic,
    qed_1loop_delta_alpha_inv_exact,
)
from .mcmc import run_tangle_mcmc
from .observables import (
    evaluate_2021_2022_from_deltas,
    evaluate_2026_from_angles,
    extract_core_crossings,
    extract_tether_angles,
)


def fibonacci_sphere_directions(n_dirs: int = 50) -> np.ndarray:
    """Generate n_dirs quasi-uniform unit vectors on S^2 via golden-angle Fibonacci lattice."""
    idx = np.arange(n_dirs, dtype=np.float64) + 0.5
    z = 1.0 - 2.0 * idx / n_dirs
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    phi = golden_angle * idx
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def lorentz_contract_coords(
    coords: np.ndarray, gamma_L: float, boost_axis: np.ndarray, center: np.ndarray | None = None
) -> np.ndarray:
    """Apply relativistic longitudinal contraction x' = c + (x-c)_perp + ((x-c).v_hat / gamma_L) * v_hat."""
    v = np.asarray(boost_axis, dtype=np.float64)
    v = v / np.linalg.norm(v)
    if center is None:
        center = np.zeros(3, dtype=np.float64)
    rel = coords - center
    par = np.einsum("...i,i->...", rel, v)
    return center + rel - ((1.0 - 1.0 / gamma_L) * par)[..., None] * v


def _contract_cap_axes(cap_axes: np.ndarray, gamma_L: float, boost_axis: np.ndarray) -> np.ndarray:
    """Contract equilibrium tether axes under the same Lorentz contraction and re-normalize to unit vectors."""
    v = np.asarray(boost_axis, dtype=np.float64)
    v = v / np.linalg.norm(v)
    par = np.einsum("...i,i->...", cap_axes, v)
    contracted = cap_axes - ((1.0 - 1.0 / gamma_L) * par)[..., None] * v
    norms = np.linalg.norm(contracted, axis=-1, keepdims=True)
    # If an axis is strictly parallel to boost_axis, direction stays unchanged
    return np.where(norms > 1e-12, contracted / np.maximum(norms, 1e-12), cap_axes)


def _measure_boosted_snapshot_set(
    snapshots: np.ndarray,
    cap_axes: np.ndarray,
    R: float,
    r_shell: float,
    gamma_L: float,
    boost_axes: np.ndarray,
    d: float = 1.0,
) -> Dict[str, float]:
    """Evaluate 2026 cone variances (perp, parallel, effective), 2026 alpha_0 (signed/trunc/clamp/resum),
    and 2021-2022 boosted crossing-angle alpha on an ensemble of snapshots contracted along boost_axes.
    """
    n_snap = len(snapshots)
    n_axes = len(boost_axes)

    all_deltas = []
    all_vt = []
    all_ph = []
    all_pol = []
    all_var_par = []
    all_var_perp = []

    for ax_idx in range(n_axes):
        v = boost_axes[ax_idx]
        v = v / np.linalg.norm(v)
        # Contracted equilibrium tether directions in the boosted frame
        c_axes = _contract_cap_axes(cap_axes, gamma_L, v)

        for si in range(n_snap):
            cfg = snapshots[si]
            # Find rest-frame core centroid first
            cr0 = extract_core_crossings(cfg, d=d)
            cen = cr0["core_centroid"]
            cfg_b = lorentz_contract_coords(cfg, gamma_L=gamma_L, boost_axis=v, center=cen)

            # Boosted crossing opening angles at the 3 core crossings
            cr_b = extract_core_crossings(cfg_b, d=d / gamma_L)
            all_deltas.append(cr_b["primary_deltas"])

            # Evaluate tether angular deviations at contracted shell radius r_eff
            # Project tether positions on the contracted oblate shell (using rest-frame radial shell
            # intersections transformed by the boost -> tracks exact material tether points!)
            ang_rest_pts = []
            n_strands, N, _ = cfg.shape
            for s in range(3):
                dists = np.linalg.norm(cfg[s] - cen[None, :], axis=1)
                i_c = max(1, min(N - 2, int(np.argmin(dists))))
                for branch, eq_ax_rest, eq_ax_boost in (
                    (cfg[s, i_c::-1], cap_axes[s, 0], c_axes[s, 0]),
                    (cfg[s, i_c:], cap_axes[s, 1], c_axes[s, 1]),
                ):
                    # First outward crossing of rest-frame shell r_shell
                    rel_b = branch - cen[None, :]
                    rads = np.linalg.norm(rel_b, axis=1)
                    out_idx = np.where(rads >= r_shell)[0]
                    k = int(out_idx[0]) if len(out_idx) > 0 else len(branch) - 1
                    q_rest = branch[k]
                    q_boost = lorentz_contract_coords(q_rest, gamma_L=gamma_L, boost_axis=v, center=cen)
                    dq = q_boost - cen
                    dq_norm = float(np.linalg.norm(dq)) + 1e-15
                    u_q = dq / dq_norm

                    # Decompose deviation from equilibrium boosted tether direction eq_ax_boost
                    # into longitudinal (in plane of eq_ax_boost & v) vs transverse (perp to v)
                    e = eq_ax_boost / (np.linalg.norm(eq_ax_boost) + 1e-15)
                    # Build local frame aligned with boost plane when possible
                    v_perp = v - float(np.dot(v, e)) * e
                    vp_norm = float(np.linalg.norm(v_perp))
                    if vp_norm > 1e-6:
                        u_par = v_perp / vp_norm
                    else:
                        ref = np.array([1.0, 0.0, 0.0]) if abs(e[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                        u_par = np.cross(e, ref)
                        u_par /= np.linalg.norm(u_par)
                    u_perp = np.cross(e, u_par)

                    xe = float(np.dot(u_q, e))
                    x_par = float(np.dot(u_q, u_par))
                    x_perp = float(np.dot(u_q, u_perp))

                    vt_m = math.atan2(x_par, xe)
                    ph_m = math.atan2(x_perp, math.hypot(xe, x_par))
                    pol_m = math.acos(max(-1.0, min(1.0, xe)))

                    all_vt.append(vt_m)
                    all_ph.append(ph_m)
                    all_pol.append(pol_m)
                    all_var_par.append(vt_m * vt_m)
                    all_var_perp.append(ph_m * ph_m)

    deltas_arr = np.concatenate(all_deltas)
    vt_arr = np.array(all_vt, dtype=np.float64)
    ph_arr = np.array(all_ph, dtype=np.float64)
    pol_arr = np.array(all_pol, dtype=np.float64)

    e26 = evaluate_2026_from_angles(vt_arr, ph_arr, pol_arr)
    e22 = evaluate_2021_2022_from_deltas(deltas_arr)

    return {
        "gamma_L": float(gamma_L),
        "sigma2_parallel": float(np.mean(all_var_par)),
        "sigma2_transverse": float(np.mean(all_var_perp)),
        "sigma2_eff": e26["sigma2_eff_polar"],
        "inv_alpha0_signed": e26["inv_alpha0_signed"],
        "inv_alpha0_trunc": e26["inv_alpha0_trunc"],
        "inv_alpha0_clamp": e26["inv_alpha0_clamp"],
        "inv_alpha0_gauss_plugin": e26["inv_alpha0_gauss_plugin"],
        "inv_alpha_resum_gauss": e26["inv_alpha_resum_gauss"],
        "mean_delta_deg": math.degrees(float(np.mean(deltas_arr))),
        "inv_alpha_2022": e22["inv_alpha_2022"],
    }


def _fit_running_models(gammas: np.ndarray, delta_inv_alpha: np.ndarray) -> Dict[str, float]:
    """Fit Delta(alpha^{-1})(gamma_L) to:
    1) Logarithmic QED-like model: y = a * ln(gamma_L)
    2) Power-law saturation model: y = A * (1 - gamma_L^{-p})
    """
    g = np.asarray(gammas, dtype=np.float64)
    y = np.asarray(delta_inv_alpha, dtype=np.float64)
    mask = np.isfinite(y) & (g >= 1.0)
    g, y = g[mask], y[mask]

    # 1. Log fit y = a * ln(g)
    ln_g = np.log(g)
    denom = float(np.dot(ln_g, ln_g))
    a_log = float(np.dot(ln_g, y) / denom) if denom > 0 else 0.0
    y_log = a_log * ln_g
    ss_tot = float(np.sum((y - np.mean(y)) ** 2)) + 1e-18
    r2_log = 1.0 - float(np.sum((y - y_log) ** 2)) / ss_tot
    rmse_log = math.sqrt(float(np.mean((y - y_log) ** 2)))

    # 2. Power-law saturation fit y = A * (1 - g^{-p})
    try:
        popt, _ = optimize.curve_fit(
            lambda x, A, p: A * (1.0 - np.power(x, -p)),
            g, y,
            p0=[y[-1], 1.5],
            bounds=([-1e4, 0.05], [1e4, 10.0]),
            maxfev=5000,
        )
        A_sat, p_sat = float(popt[0]), float(popt[1])
        y_sat = A_sat * (1.0 - np.power(g, -p_sat))
        r2_sat = 1.0 - float(np.sum((y - y_sat) ** 2)) / ss_tot
        rmse_sat = math.sqrt(float(np.mean((y - y_sat) ** 2)))
    except Exception:
        A_sat, p_sat, r2_sat, rmse_sat = float("nan"), float("nan"), float("nan"), float("nan")

    return {
        "log_slope_a": a_log,
        "log_r2": r2_log,
        "log_rmse": rmse_log,
        "sat_amplitude_A": A_sat,
        "sat_exponent_p": p_sat,
        "sat_r2": r2_sat,
        "sat_rmse": rmse_sat,
    }


def init_oblate_electron(
    R: float = 20.0,
    gamma_L: float = 2.0,
    d: float = 1.0,
    slack: float = 1.25,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build a guaranteed hard-tube-valid (code==0) 3-strand chiral electron tangle inside the
    oblate spheroid x^2 + y^2 + (gamma_L * z)^2 <= R^2 with endpoints at (+/-R,0,0), (0,+/-R,0), (0,0,+/-R/gamma_L).
    """
    from .tangles import default_bead_count, octahedral_cap_axes, _arc_length_resample, _curve_length
    from .geometry import check_config_valid_cpp
    from .topology import verify_tangle_topology

    b0 = 0.50 * d
    N_ob = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N_ob - 1) * b0
    boost_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    if gamma_L <= 1.0 + 1e-9:
        from .tangles import init_electron
        return init_electron(R=R, d=d, slack=slack, N=N_ob)

    t_dense = np.linspace(-1.0, 1.0, 2001)
    z_lim = R / gamma_L
    a_xy = 1.05 * d
    a_z = min(0.85 * d, 0.44 * z_lim)
    w = np.cos(0.5 * math.pi * t_dense) ** 2

    raw_s0 = np.column_stack([R * t_dense, +a_xy * w, -a_z * w])
    raw_s1 = np.column_stack([-a_xy * w, R * t_dense, +a_z * w])
    # Use gentler quadratic profile (1 - t^2) on S2 so its curvature at t=0 stays >> d/2 even when z_lim = 2*d
    w_s2 = 1.0 - t_dense * t_dense
    raw_s2 = np.column_stack([+a_xy * w_s2, -a_xy * w_s2, z_lim * t_dense])

    abs_t = np.abs(t_dense)
    core_f = min(0.28, 2.4 * d / R)
    s_loc = np.clip((abs_t - core_f) / (1.0 - core_f), 0.0, 1.0)
    # Bow S0 and S1 into Quadrants I (+x,+y) and III (-x,-y) via +sign(t), leaving Quadrant IV (+x,-y) 100% empty for S2!
    env_xy = np.sign(t_dense) * (np.sin(math.pi * s_loc) ** 2) * (1.0 - t_dense * t_dense)

    def fit_xy_strand(raw_pts: np.ndarray, perp: np.ndarray) -> np.ndarray:
        if _curve_length(raw_pts) >= target_len - 1e-4:
            return raw_pts
        lo, hi = 0.0, 0.90 * R
        for _ in range(50):
            m = 0.5 * (lo + hi)
            cand = raw_pts + (m * env_xy)[:, None] * perp[None, :]
            if _curve_length(cand) < target_len:
                lo = m
            else:
                hi = m
        return raw_pts + (0.5 * (lo + hi) * env_xy)[:, None] * perp[None, :]

    d1 = np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)
    d2 = np.array([-1.0, 1.0, 0.0]) / math.sqrt(2.0)
    # Smooth double-oval excursion into (+x,+y) for t>0 and (-x,-y) for t<0 (strictly disjoint from x, y axes!)
    # Smoothly bounded by (1 - t^2) with zero clamping kinks and curvature radius >> d/2 even at gamma_L = 10.
    # Keep S2 strictly inside Quadrant IV (phi in [-75 deg, -15 deg]), NEVER crossing the x or y axes!
    # t > 0 sweeps toward -15 deg (z > 0), t < 0 sweeps toward -75 deg (z < 0), separating them by > 6*d.
    r0_core = math.sqrt(2.0) * a_xy
    phi_s2 = -0.25 * math.pi + 0.14 * math.pi * t_dense - 0.14 * math.pi * np.sin(2.0 * math.pi * t_dense)
    # sin^4(pi*t) has zero 1st, 2nd, and 3rd derivatives at t=0 -> R_curv(t=0) = infinity!
    rad_env = (np.sin(math.pi * t_dense) ** 4) * np.sqrt(np.maximum(0.0, 1.0 - t_dense * t_dense))

    def build_s2(amp: float) -> np.ndarray:
        r_t = r0_core * (1.0 - t_dense * t_dense) + amp * rad_env
        return np.column_stack([r_t * np.cos(phi_s2), r_t * np.sin(phi_s2), z_lim * t_dense])

    lo, hi = 0.0, 1.45 * R
    for _ in range(50):
        m = 0.5 * (lo + hi)
        if _curve_length(build_s2(m)) < target_len * 1.015:
            lo = m
        else:
            hi = m
    dense_s2 = build_s2(0.5 * (lo + hi))

    ob_coords = np.empty((3, N_ob, 3), dtype=np.float64)
    ob_coords[0] = _arc_length_resample(fit_xy_strand(raw_s0, np.array([0.0, 1.0, 0.0])), N_ob)
    ob_coords[1] = _arc_length_resample(fit_xy_strand(raw_s1, np.array([1.0, 0.0, 0.0])), N_ob)
    ob_coords[2] = _arc_length_resample(dense_s2, N_ob)

    vcode = check_config_valid_cpp(
        ob_coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R,
        oblate_gamma=gamma_L, boost_axis=boost_z, check_hard_tube=True,
    )
    if vcode != 0:
        raise RuntimeError(f"Oblate electron initializer failed validity check (code={vcode}, R={R}, gamma_L={gamma_L})")
    _, det = verify_tangle_topology(ob_coords, R, "electron")
    if det != 3:
        raise RuntimeError(f"Oblate electron initializer wrong topology (det={det}, gamma_L={gamma_L})")

    return ob_coords, octahedral_cap_axes("electron")


def run_module3_lorentz(
    snapshots: np.ndarray,
    cap_axes: np.ndarray,
    R: float = 20.0,
    kappa: float = 2.0,
    d: float = 1.0,
    gammas: Sequence[float] = (1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 300.0, 1000.0),
    gammas_oblate: Sequence[float] = (1.0, 2.0, 5.0, 10.0),
    n_iso_dirs: int = 50,
    max_kin_snaps: int = 120,
    oblate_burnin: int = 8000,
    oblate_prod: int = 24000,
    base_seed: int = 550001,
) -> Dict[str, object]:
    """Run Module 3 (Avenue 5):
    1. Kinematic Lorentz contraction across gamma_L in [1, 10^3] (+ extrapolation to 10^5) for 3 orientations:
       z-axis, (1,1,1)/sqrt(3), and 50-direction isotropic average.
    2. Sterically re-equilibrated oblate-boundary MCMC at gamma_L in {1, 2, 5, 10} (isotropic hard tubes d=1
       inside oblate spheroid x_perp^2 + (gamma_L * x_par)^2 = R^2).
    3. Direct comparison & model fits against exact 1-loop QED running.
    """
    # Subsample decorrelated rest-frame snapshots evenly across chains
    flat_snaps = snapshots.reshape(-1, *snapshots.shape[-3:])
    if len(flat_snaps) > max_kin_snaps:
        idx = np.linspace(0, len(flat_snaps) - 1, max_kin_snaps, dtype=int)
        sub_snaps = flat_snaps[idx]
    else:
        sub_snaps = flat_snaps

    r_shell = 0.5 * R
    gamma_full = list(gammas) + [1e5]

    orientations = {
        "z_axis": np.array([[0.0, 0.0, 1.0]]),
        "c3_axis": np.array([[1.0, 1.0, 1.0]]) / math.sqrt(3.0),
        "isotropic_50": fibonacci_sphere_directions(n_iso_dirs),
    }

    kinematic_results: Dict[str, List[Dict[str, float]]] = {}
    for name, axes in orientations.items():
        # For 50 isotropic directions, use a clean stride of 24 snapshots -> 1200 evaluations per gamma_L
        snaps_use = sub_snaps[:: max(1, len(sub_snaps) // 24)] if len(axes) > 5 else sub_snaps
        rows = []
        for gL in gamma_full:
            row = _measure_boosted_snapshot_set(
                snaps_use, cap_axes=cap_axes, R=R, r_shell=r_shell,
                gamma_L=gL, boost_axes=axes, d=d,
            )
            rows.append(row)
        kinematic_results[name] = rows

    # QED 1-loop benchmark on gamma_full
    g_arr = np.array(gamma_full, dtype=np.float64)
    qed_exact = qed_1loop_delta_alpha_inv_exact(g_arr)
    qed_asym = qed_1loop_delta_alpha_inv_asymptotic(g_arr)

    # Compute Delta(alpha^{-1})(gamma_L) = alpha^{-1}(gamma_L) - alpha^{-1}(1) and fit scaling models on [1, 1000]
    fits: Dict[str, Dict[str, float]] = {}
    n_main = len(gammas)
    g_main = np.array(gammas, dtype=np.float64)
    for name, rows in kinematic_results.items():
        inv_g = np.array([r["inv_alpha0_gauss_plugin"] for r in rows[:n_main]])
        inv_s = np.array([r["inv_alpha0_signed"] for r in rows[:n_main]])
        inv_22 = np.array([r["inv_alpha_2022"] for r in rows[:n_main]])
        fits[f"{name}_2026_gauss"] = _fit_running_models(g_main, inv_g - inv_g[0])
        fits[f"{name}_2026_signed"] = _fit_running_models(g_main, inv_s - inv_s[0])
        fits[f"{name}_2022"] = _fit_running_models(g_main, inv_22 - inv_22[0])

    # Sterically re-equilibrated oblate-boundary MCMC at gamma_L in gammas_oblate along z-axis
    # Note: hard tubes keep d=1, so for oblate spheroid x_perp^2 + (gamma_L * z)^2 = R^2,
    # z-endpoints sit at +/- R / gamma_L. Ensure R / gamma_L >= 2.0*d (for R=20, gamma_L=10 -> z_end = 2.0*d!).
    oblate_results: List[Dict[str, float]] = []
    boost_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    # Build a clean rest-frame baseline config for contraction initialization
    from .tangles import init_electron

    for idx_g, gL in enumerate(gammas_oblate):
        if gL <= 1.0 + 1e-9:
            res_ob = run_tangle_mcmc(
                species="electron", R=R, kappa=kappa, d=d, slack=1.25, bc_type=0,
                n_chains=8, burnin_sweeps=oblate_burnin, prod_sweeps=oblate_prod,
                sample_interval=100, topo_check_interval=10000,
                target_rhat=1.05, target_ess=400.0, max_extensions=1,
                oblate_gamma=1.0, boost_axis=boost_z,
                base_seed=base_seed + 10000 * idx_g,
            )
        else:
            ob_coords, base_caps = init_oblate_electron(R=R, gamma_L=gL, d=d, slack=1.25)

            res_ob = run_tangle_mcmc(
                species="electron", R=R, kappa=kappa, d=d, slack=1.25, bc_type=0,
                n_chains=8, burnin_sweeps=oblate_burnin, prod_sweeps=oblate_prod,
                sample_interval=100, topo_check_interval=10000,
                target_rhat=1.05, target_ess=400.0, max_extensions=1,
                oblate_gamma=gL, boost_axis=boost_z,
                init_coords=ob_coords, init_cap_axes=base_caps,
                base_seed=base_seed + 10000 * idx_g,
            )

        ref_key = res_ob["ref_shell_key"]
        s26 = res_ob["est_2026_by_shell"][ref_key]
        oblate_results.append({
            "gamma_L": float(gL),
            "sigma2_eff": s26["sigma2_eff_polar"],
            "sigma2_eff_ci95": s26["sigma2_eff_ci95"],
            "inv_alpha0_signed": s26["inv_alpha0_signed"],
            "inv_alpha0_gauss_plugin": s26["inv_alpha0_gauss_plugin"],
            "inv_alpha_2022": res_ob["est_2021_2022"]["inv_alpha_2022"],
            "mean_delta_deg": res_ob["crossings"]["mean_delta_deg"],
            "max_rhat": res_ob["convergence"]["max_rhat"],
            "min_ess": res_ob["convergence"]["min_ess"],
        })

    return {
        "meta": {"R": R, "kappa": kappa, "d": d, "r_shell": r_shell, "n_iso_dirs": n_iso_dirs},
        "gammas_full": gamma_full,
        "qed_1loop_exact_delta_inv_alpha": qed_exact.tolist(),
        "qed_1loop_asymptotic_delta_inv_alpha": qed_asym.tolist(),
        "kinematic": kinematic_results,
        "fits": fits,
        "oblate_reequilibrated": oblate_results,
    }
