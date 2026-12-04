#!/usr/bin/env python3
"""Deterministic end-to-end Phase 1 simulation runner for Testing the Strand Conjecture.

Runs:
  0. Analytical exact benchmarks (2021, 2022, 2026 variants, de Vries fixed point, 1-loop QED).
  1. Module 1 Primary 4x4 grid: R/d in {5, 10, 20, 40} x kappa in {0.0, 0.5, 2.0, 5.0},
     8 OpenMP chains per cell, enforcing split-Rhat < 1.02 and Madras-Sokal ESS >= 1000.
  2. Module 1 Controls at R/d = 10, kappa = 2.0:
     - cone-sliding BC (alpha_cap = 30 deg)
     - slack sensitivity (lambda_slack = 1.10, 1.50)
     - achiral electron neutrino (nu_e)
     - mirror positron (e+)
     - amphicheiral figure-eight control (4_1)
  3. Module 2: 3D hard-tube steric clasp MC (static volume + dynamic trajectories across delta in 15..90 deg,
     s/d sweep, R_gamma/d sweep, curved 3-strand Module 1 core cutouts, coupled alpha integrals).
  4. Module 3: Lorentz-boost contraction across gamma_L in [1, 10^3] (+ 10^5 plateau) for 3 orientations
     + sterically re-equilibrated oblate-boundary MCMC at gamma_L in {1, 2, 5, 10} vs exact 1-loop QED.
  5. Publication-quality PNG figure generation into report/figures/.

Supports --resume to reload already-completed JSON/NPZ checkpoints in results/.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from strand_sim.analytical import (
    ALPHA_INV_CODATA_2022 as ALPHA_CODATA_INV,
    de_vries_fixed_point,
    eval_2026_gaussian_cone,
    exact_2021_closed_form,
    exact_2022_closed_form,
)
from strand_sim.clasp import run_module2_suite
from strand_sim.lorentz import run_module3_lorentz
from strand_sim.mcmc import run_tangle_mcmc
from strand_sim.plotting import generate_all_phase1_figures


DEFAULT_MEDIA_DIR = ROOT / "report" / "figures"
DEFAULT_RESULTS_DIR = ROOT / "results"


def _strip_heavy_mcmc_result(res: Dict[str, Any]) -> Dict[str, Any]:
    """Strip large numpy arrays from a run_tangle_mcmc dict so JSON serialization is compact."""
    out = {}
    for k, v in res.items():
        if k in ("final_coords", "cap_axes", "samples", "timeseries"):
            continue
        out[k] = v
    return out


def _json_default(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(f"Not JSON serializable: {type(obj)}")


def _save_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, default=_json_default)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Phase 1 Strand Conjecture alpha simulations.")
    parser.add_argument("--resume", action="store_true", help="Reuse completed section checkpoints in results/.")
    parser.add_argument("--plots-only", action="store_true", help="Only regenerate figures from saved results.")
    parser.add_argument("--media-dir", type=Path, default=DEFAULT_MEDIA_DIR)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    args = parser.parse_args()

    t_global0 = time.perf_counter()
    args.results_dir.mkdir(parents=True, exist_ok=True)

    p_summary = args.results_dir / "phase1_summary.json"
    p_arrays = args.results_dir / "phase1_arrays.npz"
    p_m1 = args.results_dir / "module1_primary.json"
    p_ctrl = args.results_dir / "module1_controls.json"
    p_m2 = args.results_dir / "module2_clasp.json"
    p_m3 = args.results_dir / "module3_lorentz.json"
    p_ref_snaps = args.results_dir / "ref_R20_k2_snapshots.npz"

    if args.plots_only:
        with open(p_summary, "r", encoding="utf-8") as f:
            summary = json.load(f)
        arrs = dict(np.load(p_arrays))
        fig_paths = generate_all_phase1_figures(summary, arrs, args.media_dir)
        print("Regenerated figures:", fig_paths)
        return

    # ------------------------------------------------------------------
    # 0. Exact Analytical Benchmarks
    # ------------------------------------------------------------------
    print("\n=== [0/5] Exact Analytical Benchmarks ===", flush=True)
    sigma2_schiller = (math.pi ** 2) / 16.0
    sa21, inv21 = exact_2021_closed_form()
    sa22, inv22 = exact_2022_closed_form()
    sigma_sch = math.pi / 4.0
    e26_signed = eval_2026_gaussian_cone(sigma_sch, mode="signed")
    e26_trunc = eval_2026_gaussian_cone(sigma_sch, mode="truncated")
    e26_clamp = eval_2026_gaussian_cone(sigma_sch, mode="clamped")
    e26_abs = eval_2026_gaussian_cone(sigma_sch, mode="abs")
    alpha_dv, inv_alpha_dv = de_vries_fixed_point(alpha_0=1.0 / e26_signed[2])
    analytical_summary = {
        "codata_inv_alpha": ALPHA_CODATA_INV,
        "exact_2021": {"sqrt_alpha": sa21, "inv_alpha": inv21},
        "exact_2022": {"sqrt_alpha": sa22, "inv_alpha": inv22},
        "exact_2026_pi2_over_16": {
            "sigma": sigma_sch,
            "sigma2": sigma2_schiller,
            "inv_alpha0_signed": e26_signed[2],
            "inv_alpha0_truncated": e26_trunc[2],
            "inv_alpha0_clamped": e26_clamp[2],
            "inv_alpha0_abs": e26_abs[2],
            "inv_alpha_resum_signed": inv_alpha_dv,
        },
        "devries_fixed_point": {"alpha": alpha_dv, "inv_alpha": inv_alpha_dv},
    }
    print(
        f"  2021: 1/alpha = {inv21:.4f} | "
        f"2022: 1/alpha = {inv22:.4f} | "
        f"2026 (sigma=pi/4): 1/alpha0_signed = {e26_signed[2]:.4f}, "
        f"1/alpha0_trunc = {e26_trunc[2]:.4f}, 1/alpha_resum = {inv_alpha_dv:.6f}",
        flush=True,
    )

    # Load existing arrays if resuming
    arrays_dict: Dict[str, np.ndarray] = {}
    if args.resume and p_arrays.exists():
        arrays_dict = dict(np.load(p_arrays))

    # ------------------------------------------------------------------
    # 1. Module 1 Primary 4x4 Sweep: R/d in {5, 10, 20, 40} x kappa in {0, 0.5, 2, 5}
    # ------------------------------------------------------------------
    print("\n=== [1/5] Module 1 Primary 4x4 Sweep (R/d x kappa) ===", flush=True)
    module1_primary: Dict[str, Any] = {}
    if args.resume and p_m1.exists():
        with open(p_m1, "r", encoding="utf-8") as f:
            module1_primary = json.load(f)

    # Tuned burn-in, production sweeps, and sample intervals per R/d so every cell hits Rhat < 1.02 & ESS >= 1000 cleanly
    sweep_plan = {
        5:  {"burnin": 6000,  "prod": 16000, "interval": 20, "topo_int": 8000,  "max_ext": 4},
        10: {"burnin": 8000,  "prod": 20000, "interval": 25, "topo_int": 10000, "max_ext": 4},
        20: {"burnin": 10000, "prod": 32000, "interval": 40, "topo_int": 16000, "max_ext": 4},
        40: {"burnin": 15000, "prod": 54000, "interval": 60, "topo_int": 27000, "max_ext": 4},
    }

    ref_samples_R20_k2 = None
    ref_cap_axes_R20_k2 = None
    if args.resume and p_ref_snaps.exists():
        d_ref = np.load(p_ref_snaps)
        ref_samples_R20_k2 = d_ref["samples"]
        ref_cap_axes_R20_k2 = d_ref["cap_axes"]

    seed_counter = 100001
    for R in [5, 10, 20, 40]:
        cfg_plan = sweep_plan[R]
        for kappa in [0.0, 0.5, 2.0, 5.0]:
            cell_key = f"R{R}_k{kappa:g}"
            seed_counter += 1000
            if args.resume and cell_key in module1_primary and f"{cell_key}_deltas" in arrays_dict:
                # Ensure we also have R20_k2 snapshots if resuming
                if cell_key != "R20_k2" or ref_samples_R20_k2 is not None:
                    c = module1_primary[cell_key]["convergence"]
                    print(f"  [RESUME] {cell_key}: Rhat={c['max_rhat']:.4f}, ESS={c['min_ess']:.0f}", flush=True)
                    continue

            t0 = time.perf_counter()
            res = run_tangle_mcmc(
                species="electron",
                R=float(R),
                d=1.0,
                kappa=float(kappa),
                slack=1.25,
                bc_type=0,
                n_chains=8,
                burnin_sweeps=cfg_plan["burnin"],
                prod_sweeps=cfg_plan["prod"],
                sample_interval=cfg_plan["interval"],
                topo_check_interval=cfg_plan["topo_int"],
                target_rhat=1.02,
                target_ess=1000.0,
                max_extensions=cfg_plan["max_ext"],
                base_seed=seed_counter,
                verbose=True,
            )
            dt = time.perf_counter() - t0
            module1_primary[cell_key] = _strip_heavy_mcmc_result(res)
            arrays_dict[f"{cell_key}_deltas"] = res["timeseries"]["deltas"].reshape(-1).astype(np.float32)
            arrays_dict[f"{cell_key}_seps"] = res["timeseries"]["seps"].reshape(-1).astype(np.float32)
            if cell_key == "R20_k2":
                # Save 2D angular distribution for Fig 2A and snapshots for Module 2 cutouts + Module 3 Lorentz
                ref_idx = len(res["shells"]) // 2
                arrays_dict["R20_k2_vt"] = res["timeseries"]["vartheta"][:, :, ref_idx, :].reshape(-1).astype(np.float32)
                arrays_dict["R20_k2_ph"] = res["timeseries"]["phi"][:, :, ref_idx, :].reshape(-1).astype(np.float32)
                ref_samples_R20_k2 = res["samples"]
                ref_cap_axes_R20_k2 = res["cap_axes"]
                np.savez_compressed(p_ref_snaps, samples=ref_samples_R20_k2, cap_axes=ref_cap_axes_R20_k2)

            _save_json(p_m1, module1_primary)
            np.savez_compressed(p_arrays, **arrays_dict)
            c = res["convergence"]
            sh50 = res["est_2026_by_shell"][res["ref_shell_key"]]
            print(
                f"  DONE {cell_key} ({dt:.1f}s): Rhat={c['max_rhat']:.4f}, ESS={c['min_ess']:.0f}, "
                f"<delta>={res['crossings']['mean_delta_deg']:.1f} deg, "
                f"1/a22={res['est_2021_2022']['inv_alpha_2022']:.1f}, "
                f"sigma2(0.5R)={sh50['sigma2_eff_polar']:.4f}, 1/a26_sig={sh50['inv_alpha0_signed']:.1f}",
                flush=True,
            )

    # ------------------------------------------------------------------
    # 2. Module 1 Secondary Controls (at R/d = 10, kappa = 2.0)
    # ------------------------------------------------------------------
    print("\n=== [2/5] Module 1 Secondary & Null Controls (R/d = 10, kappa = 2.0) ===", flush=True)
    module1_controls: Dict[str, Any] = {}
    if args.resume and p_ctrl.exists():
        with open(p_ctrl, "r", encoding="utf-8") as f:
            module1_controls = json.load(f)

    control_specs = [
        ("cone_slide",       {"species": "electron",         "R": 10.0, "kappa": 2.0, "slack": 1.25, "bc_type": 1}),
        ("slack_110",        {"species": "electron",         "R": 10.0, "kappa": 2.0, "slack": 1.10, "bc_type": 0}),
        ("slack_150",        {"species": "electron",         "R": 10.0, "kappa": 2.0, "slack": 1.50, "bc_type": 0}),
        ("neutrino",         {"species": "neutrino",         "R": 10.0, "kappa": 2.0, "slack": 1.25, "bc_type": 0}),
        ("positron",         {"species": "positron",         "R": 10.0, "kappa": 2.0, "slack": 1.25, "bc_type": 0}),
        ("amphicheiral_4_1", {"species": "amphicheiral_4_1", "R": 10.0, "kappa": 2.0, "slack": 1.25, "bc_type": 0}),
    ]
    for idx_c, (cname, spec) in enumerate(control_specs):
        if args.resume and cname in module1_controls:
            c = module1_controls[cname]["convergence"]
            print(f"  [RESUME] ctrl:{cname}: Rhat={c['max_rhat']:.4f}, ESS={c['min_ess']:.0f}", flush=True)
            continue
        t0 = time.perf_counter()
        res_c = run_tangle_mcmc(
            **spec,
            d=1.0,
            n_chains=8,
            burnin_sweeps=8000,
            prod_sweeps=20000,
            sample_interval=25,
            topo_check_interval=10000,
            target_rhat=1.02,
            target_ess=1000.0,
            max_extensions=3,
            base_seed=300001 + 1000 * idx_c,
            verbose=True,
        )
        dt = time.perf_counter() - t0
        module1_controls[cname] = _strip_heavy_mcmc_result(res_c)
        if cname == "neutrino":
            arrays_dict["ctrl_neutrino_deltas"] = res_c["timeseries"]["deltas"].reshape(-1).astype(np.float32)
            arrays_dict["ctrl_neutrino_seps"] = res_c["timeseries"]["seps"].reshape(-1).astype(np.float32)
        _save_json(p_ctrl, module1_controls)
        np.savez_compressed(p_arrays, **arrays_dict)
        c = res_c["convergence"]
        cr = res_c["crossings"]
        sh50 = res_c["est_2026_by_shell"][res_c["ref_shell_key"]]
        print(
            f"  DONE ctrl:{cname} ({dt:.1f}s): Rhat={c['max_rhat']:.4f}, ESS={c['min_ess']:.0f}, "
            f"<sum_eps>={cr['mean_signed_crossing_sum']:+.3f}+/-{cr['se_signed_crossing_sum']:.3f}, "
            f"<W>={cr['mean_writhe']:+.3f}, <L>={cr['mean_L_sum']:+.3f}, sigma2(0.5R)={sh50['sigma2_eff_polar']:.4f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # 3. Module 2: 3D Hard-Tube Steric Clasp MC
    # ------------------------------------------------------------------
    print("\n=== [3/5] Module 2: 3D Steric Clasp MC ===", flush=True)
    if args.resume and p_m2.exists():
        with open(p_m2, "r", encoding="utf-8") as f:
            module2_clasp = json.load(f)
        print("  [RESUME] Loaded module2_clasp.json", flush=True)
    else:
        t0 = time.perf_counter()
        # Extract 12 decorrelated curved core snapshots from R/d=20, kappa=2.0
        curved_snaps = None
        if ref_samples_R20_k2 is not None:
            flat_s = ref_samples_R20_k2.reshape(-1, *ref_samples_R20_k2.shape[-3:])
            sel = np.linspace(0, len(flat_s) - 1, 12, dtype=int)
            curved_snaps = flat_s[sel]
        emp_deltas_ref = arrays_dict.get("R20_k2_deltas")
        module2_clasp = run_module2_suite(
            deltas_deg=(15.0, 30.0, 45.0, 60.0, 75.0, 90.0),
            s_seps=(1.05, 1.25, 1.5, 2.0),
            R_gammas=(1.5, 2.5, 4.0, 8.0),
            curved_snapshots=curved_snaps,
            emp_deltas_module1=emp_deltas_ref,
            n_static_samples=4000,
            n_dyn_trajs=48,
            base_seed=900001,
        )
        dt = time.perf_counter() - t0
        _save_json(p_m2, module2_clasp)
        ia = module2_clasp["integrated_alpha"]
        print(
            f"  DONE Module 2 ({dt:.1f}s): static R(45)={module2_clasp['static_sweep'][2]['ratio_sector']:.3f}, "
            f"R(90)={module2_clasp['static_sweep'][5]['ratio_sector']:.3f}, "
            f"1/alpha(static+sin)={ia['static_sector']['inv_alpha_sin_delta']:.1f}, "
            f"1/alpha(static+emp)={ia['static_sector'].get('inv_alpha_emp_delta', float('nan')):.1f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # 4. Module 3: Lorentz-Boost Running vs. 1-Loop QED
    # ------------------------------------------------------------------
    print("\n=== [4/5] Module 3: Lorentz-Boost Running vs. 1-Loop QED ===", flush=True)
    if args.resume and p_m3.exists():
        with open(p_m3, "r", encoding="utf-8") as f:
            module3_lorentz = json.load(f)
        print("  [RESUME] Loaded module3_lorentz.json", flush=True)
    else:
        t0 = time.perf_counter()
        assert ref_samples_R20_k2 is not None and ref_cap_axes_R20_k2 is not None
        module3_lorentz = run_module3_lorentz(
            snapshots=ref_samples_R20_k2,
            cap_axes=ref_cap_axes_R20_k2,
            R=20.0,
            kappa=2.0,
            d=1.0,
            gammas=(1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 300.0, 1000.0),
            gammas_oblate=(1.0, 2.0, 5.0, 10.0),
            n_iso_dirs=50,
            max_kin_snaps=160,
            oblate_burnin=8000,
            oblate_prod=24000,
            base_seed=550001,
        )
        dt = time.perf_counter() - t0
        _save_json(p_m3, module3_lorentz)
        fit_iso = module3_lorentz["fits"]["isotropic_50_2026_gauss"]
        print(
            f"  DONE Module 3 ({dt:.1f}s): iso 2026 sat R^2={fit_iso['sat_r2']:.4f} (p={fit_iso['sat_exponent_p']:.2f}) "
            f"vs log R^2={fit_iso['log_r2']:.4f}; oblate gammas={[r['gamma_L'] for r in module3_lorentz['oblate_reequilibrated']]}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # 5. Consolidate Summary & Generate Figures
    # ------------------------------------------------------------------
    print("\n=== [5/5] Consolidating Phase 1 Summary & Generating Figures ===", flush=True)
    summary = {
        "analytical": analytical_summary,
        "module1_primary": module1_primary,
        "module1_controls": module1_controls,
        "module2_clasp": module2_clasp,
        "module3_lorentz": module3_lorentz,
        "total_elapsed_sec": time.perf_counter() - t_global0,
    }
    _save_json(p_summary, summary)
    np.savez_compressed(p_arrays, **arrays_dict)

    fig_paths = generate_all_phase1_figures(summary, arrays_dict, args.media_dir)
    for k, fp in fig_paths.items():
        sz = Path(fp).stat().st_size
        print(f"  Generated {k}: {fp} ({sz:,} bytes)", flush=True)

    print(f"\nPhase 1 complete in {time.perf_counter() - t_global0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
