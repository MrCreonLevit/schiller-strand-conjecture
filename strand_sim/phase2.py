"""Phase 2 analysis helpers: multi-species charge universality and tight-vs-thermal comparison."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

from .analytical import kernel_delta_2021
from .mcmc import block_bootstrap_ci, run_tangle_mcmc
from .observables import delta_vs_sin_metrics, evaluate_2021_2022_from_deltas
from .tangles import SPECIES_INFO
from .tighten import multi_start_tighten


CHARGED_SPECIES: Tuple[str, ...] = ("electron", "muon", "d_quark", "u_quark", "w_boson")
CONTROL_SPECIES: Tuple[str, ...] = ("positron", "amphicheiral_4_1")


def load_phase1_clasp_curve(phase1_summary_path: str | Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load the Phase 1 Module 2 empirical clasp ratio R(delta) = p_i(delta)/p_d(delta) curves."""
    p = Path(phase1_summary_path)
    if not p.exists():
        # Analytical fallback if Phase 1 summary is not present (e.g. isolated unit test)
        deltas = np.radians([15.0, 30.0, 45.0, 60.0, 75.0, 90.0])
        r_stat = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        r_dyn = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        return deltas, r_stat, r_dyn

    data = json.loads(p.read_text())
    m2 = data["module2_clasp"]
    deltas = np.array([float(v) for v in m2["deltas_rad"]], dtype=np.float64)
    r_stat = np.array([float(pt["ratio_sector"]) for pt in m2["static_sweep"]], dtype=np.float64)
    r_dyn = np.array([float(pt["ratio_sector"]) for pt in m2["dynamic_sweep"]], dtype=np.float64)
    return deltas, r_stat, r_dyn


def evaluate_coupled_clasp_alpha(
    deltas_rad: np.ndarray,
    clasp_deltas_rad: np.ndarray,
    clasp_ratio: np.ndarray,
) -> Dict[str, float]:
    """Evaluate coupled Module 1 x Module 2 2022 alpha estimator using empirical R(delta) = p_i/p_d.

    In Schiller's 2022 formula, sqrt(alpha_2022) = E[ kernel_delta_2021(delta) * R(delta) ].
    """
    d_arr = np.asarray(deltas_rad, dtype=np.float64)
    r_interp = np.interp(d_arr, clasp_deltas_rad, clasp_ratio)
    k21 = kernel_delta_2021(d_arr)
    sa_coupled = float(np.mean(k21 * r_interp))
    inv_a = 1.0 / (sa_coupled * sa_coupled) if sa_coupled > 1e-15 else float("inf")
    return {
        "mean_R_delta": float(np.mean(r_interp)),
        "sqrt_alpha_coupled": sa_coupled,
        "alpha_coupled": sa_coupled * sa_coupled,
        "inv_alpha_coupled": inv_a,
    }


def compute_universality_table(
    species_results: Dict[str, Dict[str, object]],
    clasp_curve: Tuple[np.ndarray, np.ndarray, np.ndarray],
    kappa: float,
    ref_shell: str = "5.00",
) -> Dict[str, object]:
    """Compute cross-species charge-universality metrics at a fixed kappa relative to the electron.

    Tests BOTH:
      1. Intrinsic per-unit-charge universality: alpha_X^est / alpha_e^est (should equal 1.000
         if each crossing/tether fluctuation yields a universal fine-structure constant alpha
         independent of tangle topology, with species charge Q_X entering as an overall Q_X^2 factor).
      2. Raw Q^2-scaled universality: (alpha_X^est / Q_X^2) / alpha_e^est (relevant if one
         hypothesized that raw tangle geometry already encodes Q_X^2 * alpha directly).
    """
    c_deltas, c_stat, c_dyn = clasp_curve
    e_res = species_results["electron"]

    def _extract_metrics(sp: str, res: Dict[str, object]) -> Dict[str, float]:
        q = float(SPECIES_INFO[sp]["charge"])
        q2 = q * q
        sh = res["est_2026_by_shell"][ref_shell]
        inv21 = float(res["est_2021_2022"]["inv_alpha_2021"])
        inv22 = float(res["est_2021_2022"]["inv_alpha_2022"])
        inv26_sig = float(sh["inv_alpha0_signed"])
        inv26_trn = float(sh["inv_alpha0_trunc"])
        inv26_res = float(sh["inv_alpha0_rescaled_signed"])
        inv26_gau = float(sh["inv_alpha0_gauss_plugin"])
        inv26_res_gau = float(sh["inv_alpha0_rescaled_gauss"])
        sigma2 = float(sh["sigma2_eff_polar"])
        inv_m2_stat = float(res["coupled_clasp"]["static"]["inv_alpha_coupled"])
        inv_m2_dyn = float(res["coupled_clasp"]["dynamic"]["inv_alpha_coupled"])

        # Also all-crossings 2022 estimator (crucial for 2-crossing u_quark and 9-crossing muon)
        inv22_all = float(res["est_2021_2022_all_crossings"]["inv_alpha_2022"])

        return {
            "charge_Q": q,
            "charge_Q2": q2,
            "mean_delta_deg": float(res["crossings"]["mean_delta_deg"]),
            "mean_all_delta_deg": float(res["crossings_all"]["mean_delta_deg"]),
            "mean_sep_d": float(res["crossings"]["mean_sep_d"]),
            "mean_L_sum": float(res["crossings"]["mean_L_sum"]),
            "mean_writhe": float(res["crossings"]["mean_writhe"]),
            "sigma2_eff": sigma2,
            "sigma_eff_deg": float(sh["sigma_eff_deg"]),
            "sigma2_eff_ci95_lo": float(sh["sigma2_eff_ci95"][0]),
            "sigma2_eff_ci95_hi": float(sh["sigma2_eff_ci95"][1]),
            "inv_alpha_2021": inv21,
            "inv_alpha_2022": inv22,
            "inv_alpha_2022_all": inv22_all,
            "inv_alpha_m2_static": inv_m2_stat,
            "inv_alpha_m2_dynamic": inv_m2_dyn,
            "inv_alpha0_2026_signed": inv26_sig,
            "inv_alpha0_2026_trunc": inv26_trn,
            "inv_alpha0_2026_gauss": inv26_gau,
            "inv_alpha0_2026_rescaled_signed": inv26_res,
            "inv_alpha0_2026_rescaled_gauss": inv26_res_gau,
            "alpha_2022": 1.0 / inv22 if math.isfinite(inv22) else 0.0,
            "alpha_2022_all": 1.0 / inv22_all if math.isfinite(inv22_all) else 0.0,
            "alpha_m2_static": 1.0 / inv_m2_stat if math.isfinite(inv_m2_stat) else 0.0,
            "alpha_m2_dynamic": 1.0 / inv_m2_dyn if math.isfinite(inv_m2_dyn) else 0.0,
            "alpha0_2026_signed": 1.0 / inv26_sig if math.isfinite(inv26_sig) else 0.0,
            "alpha0_2026_trunc": 1.0 / inv26_trn if math.isfinite(inv26_trn) else 0.0,
            "alpha0_2026_rescaled_signed": 1.0 / inv26_res if math.isfinite(inv26_res) else 0.0,
        }

    e_m = _extract_metrics("electron", e_res)
    rows: Dict[str, Dict[str, float]] = {}

    for sp, res in species_results.items():
        m = _extract_metrics(sp, res)
        q2 = m["charge_Q2"]

        # Ratios of intrinsic alpha_X / alpha_e (ideal universal value = 1.000)
        for key in (
            "alpha_2022",
            "alpha_2022_all",
            "alpha_m2_static",
            "alpha_m2_dynamic",
            "alpha0_2026_signed",
            "alpha0_2026_trunc",
            "alpha0_2026_rescaled_signed",
        ):
            ref_val = e_m[key]
            ratio = (m[key] / ref_val) if ref_val > 1e-15 else float("nan")
            m[f"ratio_to_e_{key}"] = ratio
            m[f"frac_dev_{key}"] = abs(ratio - 1.0) if math.isfinite(ratio) else float("nan")
            if q2 > 1e-12 and math.isfinite(ratio):
                m[f"ratio_over_Q2_{key}"] = ratio / q2
            else:
                m[f"ratio_over_Q2_{key}"] = float("nan")

        # Tether variance ratio sigma^2_X / sigma^2_e
        m["ratio_sigma2_to_e"] = m["sigma2_eff"] / e_m["sigma2_eff"]
        m["frac_dev_sigma2"] = abs(m["ratio_sigma2_to_e"] - 1.0)
        rows[sp] = m

    # Aggregate max fractional universality breaking across the 5 charged species
    charged_present = [sp for sp in CHARGED_SPECIES if sp in rows]
    max_dev = {}
    for metric_key in (
        "frac_dev_sigma2",
        "frac_dev_alpha_2022",
        "frac_dev_alpha_2022_all",
        "frac_dev_alpha_m2_static",
        "frac_dev_alpha0_2026_signed",
        "frac_dev_alpha0_2026_trunc",
        "frac_dev_alpha0_2026_rescaled_signed",
    ):
        vals = [rows[sp][metric_key] for sp in charged_present if math.isfinite(rows[sp][metric_key])]
        max_dev[metric_key] = float(max(vals)) if vals else float("nan")

    return {
        "kappa": float(kappa),
        "ref_shell": ref_shell,
        "species": rows,
        "max_fractional_deviation_charged": max_dev,
    }


def run_phase2_species_cell(
    species: str,
    R: float,
    kappa: float,
    clasp_curve: Tuple[np.ndarray, np.ndarray, np.ndarray],
    n_chains: int = 8,
    burnin_sweeps: int = 18000,
    prod_sweeps: int = 45000,
    sample_interval: int = 100,
    target_rhat: float = 1.02,
    target_ess: float = 1000.0,
    max_extensions: int = 4,
    base_seed: int = 20260401,
    verbose: bool = True,
) -> Dict[str, object]:
    """Run one converged Phase 2 MCMC cell and attach all-crossings + Module 2 coupled clasp metrics."""
    res = run_tangle_mcmc(
        species=species,
        R=R,
        kappa=kappa,
        d=1.0,
        slack=1.25,
        bc_type=0,
        n_chains=n_chains,
        burnin_sweeps=burnin_sweeps,
        prod_sweeps=prod_sweeps,
        sample_interval=sample_interval,
        topo_check_interval=10000,
        target_rhat=target_rhat,
        target_ess=target_ess,
        max_extensions=max_extensions,
        base_seed=base_seed,
        verify_topology=True,
        verbose=verbose,
    )

    ts = res["timeseries"]
    c_deltas, c_stat, c_dyn = clasp_curve
    bl_len = int(res["convergence"]["block_len_samples"])

    # Coupled Module 1 x Module 2 clasp estimator + 95% block-bootstrap CI
    prim_deltas = ts["deltas"]  # (M, T, n_pairs)
    coupled_stat = evaluate_coupled_clasp_alpha(prim_deltas.reshape(-1), c_deltas, c_stat)
    coupled_dyn = evaluate_coupled_clasp_alpha(prim_deltas.reshape(-1), c_deltas, c_dyn)
    _, st_lo, st_hi = block_bootstrap_ci(
        prim_deltas,
        lambda a: evaluate_coupled_clasp_alpha(a.reshape(-1), c_deltas, c_stat)["inv_alpha_coupled"],
        block_len=bl_len, seed=base_seed + 71,
    )
    _, dy_lo, dy_hi = block_bootstrap_ci(
        prim_deltas,
        lambda a: evaluate_coupled_clasp_alpha(a.reshape(-1), c_deltas, c_dyn)["inv_alpha_coupled"],
        block_len=bl_len, seed=base_seed + 73,
    )
    coupled_stat["inv_alpha_coupled_ci95"] = [st_lo, st_hi]
    coupled_dyn["inv_alpha_coupled_ci95"] = [dy_lo, dy_hi]

    # All-crossings (primary + secondary local minima < 3d) metrics
    all_deltas = ts["all_deltas"]
    all_seps = ts["all_seps"]
    res["crossings_all"] = {
        **delta_vs_sin_metrics(all_deltas),
        "mean_sep_d": float(np.mean(all_seps)),
        "median_sep_d": float(np.median(all_seps)),
        "total_crossings_sampled": int(len(all_deltas)),
        "mean_crossings_per_snapshot": float(len(all_deltas) / res["meta"]["total_snapshots"]),
    }
    res["est_2021_2022_all_crossings"] = evaluate_2021_2022_from_deltas(all_deltas)
    res["coupled_clasp"] = {
        "static": coupled_stat,
        "dynamic": coupled_dyn,
    }
    return res
