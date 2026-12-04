#!/usr/bin/env python3
"""Production runner for tight-tangle ropelength minimization & multi-species charge universality.

Usage:
  python3 scripts/run_phase2.py --resume
  python3 scripts/run_phase2.py --plots-only
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict

import numpy as np

# Ensure package importable when run from anywhere
ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from strand_sim.phase2 import (
    CHARGED_SPECIES,
    CONTROL_SPECIES,
    compute_universality_table,
    load_phase1_clasp_curve,
    run_phase2_species_cell,
)
from strand_sim.phase2_plotting import (
    generate_fig5_universality,
    generate_fig6_tight_vs_thermal,
)
from strand_sim.tighten import multi_start_tighten


DEFAULT_MEDIA_DIR = ROOT / "report" / "figures"
RESULTS_DIR = ROOT / "results"
CKPT_DIR = RESULTS_DIR / "phase2_checkpoints"
PHASE1_SUMMARY = RESULTS_DIR / "phase1_summary.json"
PHASE2_SUMMARY = RESULTS_DIR / "phase2_summary.json"
PHASE2_ARRAYS = RESULTS_DIR / "phase2_arrays.npz"


def _strip_heavy_mcmc(res: Dict[str, Any]) -> Dict[str, Any]:
    """Strip large raw arrays before writing JSON summaries/checkpoints."""
    out = {}
    for k, v in res.items():
        if k in ("samples", "timeseries", "final_coords", "cap_axes"):
            continue
        out[k] = v
    return out


def _strip_heavy_tight(ms: Dict[str, Any]) -> Dict[str, Any]:
    out = dict(ms)
    best_clean = {k: v for k, v in ms["best"].items() if k != "coords_tight"}
    out["best"] = best_clean
    return out


def run_production(
    resume: bool = True,
    plots_only: bool = False,
    media_dir: Path = DEFAULT_MEDIA_DIR,
) -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    media_dir.mkdir(parents=True, exist_ok=True)

    phase1_data = json.loads(PHASE1_SUMMARY.read_text()) if PHASE1_SUMMARY.exists() else None
    clasp_curve = load_phase1_clasp_curve(PHASE1_SUMMARY)

    if plots_only:
        summary = json.loads(PHASE2_SUMMARY.read_text())
        arrays = dict(np.load(PHASE2_ARRAYS))
        generate_fig5_universality(summary, arrays, media_dir / "fig5_phase2_universality.png")
        generate_fig6_tight_vs_thermal(summary, arrays, phase1_data, media_dir / "fig6_phase2_tight_vs_thermal.png")
        print("Regenerated Phase 2 plots successfully.", flush=True)
        return

    t_global = time.perf_counter()
    mcmc_summaries: Dict[str, Dict[str, Any]] = {}
    saved_arrays: Dict[str, np.ndarray] = {}
    mcmc_final_coords: Dict[str, np.ndarray] = {}

    # -------------------------------------------------------------------------
    # PART B FIRST: Converged 8-chain MCMC across all 5 charged species + controls
    # (We run Part B first so we can feed 3 equilibrated MCMC snapshots directly
    #  into Part A's multi-start tight-tangle minimizer!)
    # -------------------------------------------------------------------------
    print("=== PHASE 2 PART B: Multi-Species Charge Universality MCMC (R/d = 10) ===", flush=True)
    schedule = []
    for sp in CHARGED_SPECIES:
        schedule.append((sp, 0.0))
        schedule.append((sp, 2.0))
    for sp in CONTROL_SPECIES:
        schedule.append((sp, 2.0))

    for idx, (sp, kappa) in enumerate(schedule):
        cell_key = f"{sp}_k{kappa:.1f}"
        ckpt_json = CKPT_DIR / f"mcmc_{cell_key}.json"
        ckpt_npz = CKPT_DIR / f"mcmc_{cell_key}.npz"

        if resume and ckpt_json.exists() and ckpt_npz.exists():
            print(f"[RESUME] Loading {cell_key} from checkpoint.", flush=True)
            mcmc_summaries[cell_key] = json.loads(ckpt_json.read_text())
            npz = np.load(ckpt_npz)
            saved_arrays[f"mcmc_{cell_key}_deltas"] = npz["deltas"]
            saved_arrays[f"mcmc_{cell_key}_all_deltas"] = npz["all_deltas"]
            saved_arrays[f"mcmc_{cell_key}_seps"] = npz["seps"]
            saved_arrays[f"mcmc_{cell_key}_polar_r5"] = npz["polar_r5"]
            mcmc_final_coords[cell_key] = npz["final_coords"]
            continue

        print(f"[RUN {idx+1:2d}/{len(schedule)}] {cell_key} (R=10, 8 chains)...", flush=True)
        # Match Phase 1 R/d=10 protocol (burnin=8000, prod=20000, interval=25 -> 6,400 snapshots, auto-extends to ESS>=1000)
        burn = 8000 if sp != "muon" else 10000
        prod = 20000 if sp != "muon" else 24000
        res = run_phase2_species_cell(
            species=sp, R=10.0, kappa=kappa, clasp_curve=clasp_curve,
            n_chains=8, burnin_sweeps=burn, prod_sweeps=prod,
            sample_interval=25, target_rhat=1.02, target_ess=1000.0,
            max_extensions=4, base_seed=20265001 + 10000 * idx, verbose=True,
        )
        clean = _strip_heavy_mcmc(res)
        mcmc_summaries[cell_key] = clean
        ts = res["timeseries"]
        shells = res["shells"]
        r5_idx = min(range(len(shells)), key=lambda i: abs(shells[i] - 5.0))
        saved_arrays[f"mcmc_{cell_key}_deltas"] = ts["deltas"]
        saved_arrays[f"mcmc_{cell_key}_all_deltas"] = ts["all_deltas"]
        saved_arrays[f"mcmc_{cell_key}_seps"] = ts["seps"]
        saved_arrays[f"mcmc_{cell_key}_polar_r5"] = ts["polar"][:, :, r5_idx, :]
        mcmc_final_coords[cell_key] = res["final_coords"]

        ckpt_json.write_text(json.dumps(clean, indent=2))
        np.savez_compressed(
            ckpt_npz,
            deltas=ts["deltas"],
            all_deltas=ts["all_deltas"],
            seps=ts["seps"],
            polar_r5=ts["polar"][:, :, r5_idx, :],
            final_coords=res["final_coords"],
        )
        print(
            f"  DONE {cell_key}: Rhat={clean['convergence']['max_rhat']:.4f}, "
            f"ESS={clean['convergence']['min_ess']:.0f}, "
            f"d={clean['crossings']['mean_delta_deg']:.2f}deg, "
            f"sig2(5d)={clean['est_2026_by_shell']['5.00']['sigma2_eff_polar']:.4f}, "
            f"1/a22={clean['est_2021_2022']['inv_alpha_2022']:.1f}, "
            f"({clean['meta']['elapsed_sec']:.1f}s)",
            flush=True,
        )

    # Universality tables at kappa = 0.0 and kappa = 2.0 (at both r = 5.0d and r = 2.5d)
    univ_k0 = compute_universality_table(
        {sp: mcmc_summaries[f"{sp}_k0.0"] for sp in CHARGED_SPECIES},
        clasp_curve=clasp_curve, kappa=0.0, ref_shell="5.00",
    )
    univ_k2 = compute_universality_table(
        {sp: mcmc_summaries[f"{sp}_k2.0"] for sp in (*CHARGED_SPECIES, *CONTROL_SPECIES)},
        clasp_curve=clasp_curve, kappa=2.0, ref_shell="5.00",
    )
    univ_k2_r25 = compute_universality_table(
        {sp: mcmc_summaries[f"{sp}_k2.0"] for sp in (*CHARGED_SPECIES, *CONTROL_SPECIES)},
        clasp_curve=clasp_curve, kappa=2.0, ref_shell="2.50",
    )

    # -------------------------------------------------------------------------
    # PART A: Constrained Tight-Tangle Ropelength Minimization
    # -------------------------------------------------------------------------
    print("\n=== PHASE 2 PART A1: Electron Tight-Tangle R/d Sweep (R in {5, 10, 20}) ===", flush=True)
    tight_electron_R: Dict[str, Any] = {}
    for R_val in (5.0, 10.0, 20.0):
        rkey = f"R{int(R_val)}"
        ckpt_json = CKPT_DIR / f"tight_electron_{rkey}.json"
        ckpt_npz = CKPT_DIR / f"tight_electron_{rkey}.npz"
        if resume and ckpt_json.exists() and ckpt_npz.exists():
            print(f"[RESUME] Loading tight electron {rkey}.", flush=True)
            tight_electron_R[rkey] = json.loads(ckpt_json.read_text())
            saved_arrays[f"tight_electron_{rkey}_coords"] = np.load(ckpt_npz)["coords_tight"]
            continue

        extra = None
        if abs(R_val - 10.0) < 1e-6 and "electron_k2.0" in mcmc_final_coords:
            extra = [mcmc_final_coords["electron_k2.0"][i] for i in range(3)]
        n_sw = 3500 if R_val <= 10.0 else 16000
        ms = multi_start_tighten(
            "electron", R=R_val, d=1.0, extra_starts=extra,
            n_sweeps=n_sw, base_seed=20267001 + int(R_val) * 100, record_interval=25,
        )
        best_coords = ms["best"]["coords_tight"]
        clean = _strip_heavy_tight(ms)
        tight_electron_R[rkey] = clean
        saved_arrays[f"tight_electron_{rkey}_coords"] = best_coords
        ckpt_json.write_text(json.dumps(clean, indent=2))
        np.savez_compressed(ckpt_npz, coords_tight=best_coords)
        b = clean["best"]
        print(
            f"  DONE electron {rkey}: L_tight={b['L_tight']:.3f} (ex={b['excess_ropelength_d']:+.3f}d, "
            f"spread={clean['L_tight_spread_d']:.4f}d), d={b['mean_primary_delta_deg']:.2f}deg, "
            f"sep={b['min_sep_d']:.4f}d, det={b['alexander_det']}",
            flush=True,
        )

    print("\n=== PHASE 2 PART A2: Multi-Species Tight-Tangle Geometry (R/d = 10, 4 starts each) ===", flush=True)
    tight_species_R10: Dict[str, Any] = {}
    for idx, sp in enumerate((*CHARGED_SPECIES, *CONTROL_SPECIES)):
        ckpt_json = CKPT_DIR / f"tight_{sp}_R10.json"
        ckpt_npz = CKPT_DIR / f"tight_{sp}_R10.npz"
        if resume and ckpt_json.exists() and ckpt_npz.exists():
            print(f"[RESUME] Loading tight {sp} R10.", flush=True)
            tight_species_R10[sp] = json.loads(ckpt_json.read_text())
            saved_arrays[f"tight_{sp}_R10_coords"] = np.load(ckpt_npz)["coords_tight"]
            continue

        # Feed 3 equilibrated thermal snapshots from kappa=2.0 MCMC + canonical analytical init = 4 starts!
        mc_key = f"{sp}_k2.0"
        extra = [mcmc_final_coords[mc_key][i] for i in range(3)] if mc_key in mcmc_final_coords else None
        n_sw = 4500 if sp == "muon" else 3500
        ms = multi_start_tighten(
            sp, R=10.0, d=1.0, extra_starts=extra,
            n_sweeps=n_sw, base_seed=20268001 + 500 * idx, record_interval=25,
        )
        best_coords = ms["best"]["coords_tight"]
        clean = _strip_heavy_tight(ms)
        tight_species_R10[sp] = clean
        saved_arrays[f"tight_{sp}_R10_coords"] = best_coords
        ckpt_json.write_text(json.dumps(clean, indent=2))
        np.savez_compressed(ckpt_npz, coords_tight=best_coords)
        b = clean["best"]
        print(
            f"  DONE tight {sp:16s}: L={b['L_tight']:.3f} (ex={b['excess_ropelength_d']:+.3f}d, "
            f"spread={clean['L_tight_spread_d']:.4f}d), d_prim={b['mean_primary_delta_deg']:.1f}deg, "
            f"d_all={b['mean_all_delta_deg']:.1f}deg, sep={b['min_sep_d']:.4f}d, rc={b['min_rcurv_d']:.3f}d, "
            f"det={b['alexander_det']}",
            flush=True,
        )

    summary = {
        "meta": {
            "phase": 2,
            "total_elapsed_sec": time.perf_counter() - t_global,
            "charged_species": list(CHARGED_SPECIES),
            "control_species": list(CONTROL_SPECIES),
            "R_production": 10.0,
        },
        "mcmc_cells": mcmc_summaries,
        "universality": {
            "kappa_0.0": univ_k0,
            "kappa_2.0": univ_k2,
            "kappa_2.0_r2.5": univ_k2_r25,
        },
        "tight_electron_R_sweep": tight_electron_R,
        "tight_species_R10": tight_species_R10,
    }

    PHASE2_SUMMARY.write_text(json.dumps(summary, indent=2))
    np.savez_compressed(PHASE2_ARRAYS, **saved_arrays)
    print(f"\nSaved Phase 2 summary -> {PHASE2_SUMMARY}", flush=True)
    print(f"Saved Phase 2 arrays  -> {PHASE2_ARRAYS}", flush=True)

    # Generate publication figures into media_dir (default: report/figures/)
    fig5_path = media_dir / "fig5_phase2_universality.png"
    fig6_path = media_dir / "fig6_phase2_tight_vs_thermal.png"
    generate_fig5_universality(summary, saved_arrays, fig5_path)
    generate_fig6_tight_vs_thermal(summary, saved_arrays, phase1_data, fig6_path)
    print(f"Saved Fig 5 -> {fig5_path}", flush=True)
    print(f"Saved Fig 6 -> {fig6_path}", flush=True)
    print(f"=== PHASE 2 PRODUCTION COMPLETE in {summary['meta']['total_elapsed_sec']:.1f}s ===", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run tight-tangle ropelength & multi-species charge universality simulations.")
    parser.add_argument("--resume", action="store_true", default=True, help="Resume from existing checkpoints.")
    parser.add_argument("--no-resume", dest="resume", action="store_false", help="Re-run all cells from scratch.")
    parser.add_argument("--plots-only", action="store_true", default=False, help="Regenerate figures from saved Phase 2 results.")
    parser.add_argument("--media-dir", type=Path, default=DEFAULT_MEDIA_DIR, help="Output directory for generated PNG figures.")
    args = parser.parse_args()
    run_production(resume=args.resume, plots_only=args.plots_only, media_dir=args.media_dir)


if __name__ == "__main__":
    main()
