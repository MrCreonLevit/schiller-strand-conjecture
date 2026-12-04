"""Publication-quality figure generation for Phase 1 of the Strand Conjecture alpha simulation.

Produces the four Phase 1 deliverables under the configured media directory:
  1. fig1_crossing_angles_and_separations.png
  2. fig2_tether_cones_measure_sweep.png
  3. fig3_clasp_ratio_pi_pd.png
  4. fig4_lorentz_boost_running.png
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .analytical import (
    ALPHA_INV_CODATA_2022 as ALPHA_CODATA_INV,
    exact_2021_closed_form,
    exact_2022_closed_form,
    eval_2026_gaussian_cone,
)


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "figure.dpi": 160,
        "savefig.dpi": 220,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def plot_fig1_crossing_angles_and_separations(
    data: Dict[str, Any],
    arrays: Dict[str, np.ndarray],
    out_path: Path,
) -> None:
    """Fig 1: Empirical P(delta) vs sin(delta) and P(s/d) across (kappa, R/d) plus nu_e null control."""
    _setup_style()
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2))
    fig.suptitle(
        "Module 1 (3-Strand Electron MCMC): Core Crossing-Angle & Separation Distributions vs. Schiller's $P(\\delta)=\\sin\\delta$",
        fontsize=12.5, fontweight="bold", y=0.98,
    )

    # Panel A: P(delta) across kappa at R/d = 20 vs sin(delta)
    ax = axes[0, 0]
    d_grid = np.linspace(0.0, 0.5 * math.pi, 300)
    ax.plot(np.degrees(d_grid), np.sin(d_grid) * math.pi / 180.0, "k--", lw=2.2, label="Schiller assumed $\\sin\\delta$ ($\\langle\\delta\\rangle=57.3^\\circ$)")
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
    for idx, kappa in enumerate([0.0, 0.5, 2.0, 5.0]):
        key = f"R20_k{kappa:g}_deltas"
        if key in arrays:
            vals_deg = np.degrees(arrays[key])
            hist, edges = np.histogram(vals_deg, bins=36, range=(0.0, 90.0), density=True)
            centers = 0.5 * (edges[:-1] + edges[1:])
            cell = data["module1_primary"][f"R20_k{kappa:g}"]
            ax.plot(
                centers, hist, color=colors[idx], lw=1.8,
                label=f"$\\kappa={kappa:g}$ ($\\langle\\delta\\rangle={cell['crossings']['mean_delta_deg']:.1f}^\\circ$, KS={cell['crossings']['ks_stat_vs_sin']:.3f})",
            )
    ax.set_xlabel("Core Crossing Angle $\\delta$ (degrees)")
    ax.set_ylabel("Probability Density $P(\\delta)$ (deg$^{-1}$)")
    ax.set_title("A. Crossing-Angle PDF $P(\\delta)$ at $R/d = 20$ vs. Bending Stiffness $\\kappa$")
    ax.set_xlim(0, 90)
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    # Panel B: P(delta) across R/d at kappa = 2.0 plus nu_e null control
    ax = axes[0, 1]
    ax.plot(np.degrees(d_grid), np.sin(d_grid) * math.pi / 180.0, "k--", lw=2.0, label="Assumed $\\sin\\delta$")
    r_colors = ["#9467bd", "#1f77b4", "#2ca02c", "#e377c2"]
    for idx, R in enumerate([5, 10, 20, 40]):
        key = f"R{R}_k2_deltas"
        if key in arrays:
            vals_deg = np.degrees(arrays[key])
            hist, edges = np.histogram(vals_deg, bins=36, range=(0.0, 90.0), density=True)
            centers = 0.5 * (edges[:-1] + edges[1:])
            cell = data["module1_primary"][f"R{R}_k2"]
            ax.plot(
                centers, hist, color=r_colors[idx], lw=1.8,
                label=f"$e^-$ $R/d={R}$ ($\\langle\\delta\\rangle={cell['crossings']['mean_delta_deg']:.1f}^\\circ$)",
            )
    if "ctrl_neutrino_deltas" in arrays:
        vals_deg = np.degrees(arrays["ctrl_neutrino_deltas"])
        hist, edges = np.histogram(vals_deg, bins=36, range=(0.0, 90.0), density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        c_nu = data["module1_controls"]["neutrino"]
        ax.plot(
            centers, hist, color="#555555", ls=":", lw=2.0,
            label=f"$\\nu_e$ null ($R/d=10$, $\\langle\\sum\\epsilon\\rangle={c_nu['crossings']['mean_signed_crossing_sum']:+.2f}$)",
        )
    ax.set_xlabel("Core Crossing Angle $\\delta$ (degrees)")
    ax.set_ylabel("Probability Density $P(\\delta)$ (deg$^{-1}$)")
    ax.set_title("B. Finite-Size Scaling ($R/d=5..40$, $\\kappa=2$) & Achiral $\\nu_e$ Control")
    ax.set_xlim(0, 90)
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    # Panel C: Core inter-strand minimal separation P(s/d)
    ax = axes[1, 0]
    for idx, kappa in enumerate([0.0, 0.5, 2.0, 5.0]):
        key = f"R20_k{kappa:g}_seps"
        if key in arrays:
            seps = arrays[key]
            hi = min(float(np.percentile(seps, 99.0)), 6.0)
            hist, edges = np.histogram(seps, bins=40, range=(1.0, max(3.5, hi)), density=True)
            centers = 0.5 * (edges[:-1] + edges[1:])
            cell = data["module1_primary"][f"R20_k{kappa:g}"]
            ax.plot(
                centers, hist, color=colors[idx], lw=1.8,
                label=f"$\\kappa={kappa:g}$ (median $s/d={cell['crossings']['median_sep_d']:.2f}$)",
            )
    if "ctrl_neutrino_seps" in arrays:
        seps = arrays["ctrl_neutrino_seps"]
        hist, edges = np.histogram(seps, bins=40, range=(1.0, 6.0), density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        ax.plot(centers, hist, color="#555555", ls=":", lw=2.0, label="$\\nu_e$ null ($R/d=10$)")
    ax.axvline(1.0, color="crimson", ls="-.", lw=1.4, label="Hard-tube contact $s/d = 1$")
    ax.set_xlabel("Minimal Pairwise Inter-Strand Separation $s / d$")
    ax.set_ylabel("Probability Density $P(s/d)$")
    ax.set_title("C. Core Inter-Strand Separation Distribution $P(s/d)$ at $R/d = 20$")
    ax.set_xlim(0.9, 5.5)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel D: Implied 2021-2022 1/alpha across (kappa, R/d) vs analytical sin(delta) & CODATA
    ax = axes[1, 1]
    Rs = [5, 10, 20, 40]
    for idx, kappa in enumerate([0.0, 0.5, 2.0, 5.0]):
        ys, lo_err, hi_err = [], [], []
        for R in Rs:
            cell = data["module1_primary"][f"R{R}_k{kappa:g}"]
            val = cell["est_2021_2022"]["inv_alpha_2022"]
            ci = cell["est_2021_2022"]["inv_alpha_2022_ci95"]
            ys.append(val)
            lo_err.append(max(0.0, val - ci[0]))
            hi_err.append(max(0.0, ci[1] - val))
        ax.errorbar(
            Rs, ys, yerr=[lo_err, hi_err], marker="o", lw=1.8, capsize=3.5,
            color=colors[idx], label=f"$\\kappa={kappa:g}$ (empirical $P(\\delta)$)",
        )
    ref22 = exact_2022_closed_form()[1]
    ax.axhline(ref22, color="black", ls="--", lw=1.6, label=f"Schiller 2022 ($\\sin\\delta$): {ref22:.1f}")
    ax.axhline(ALPHA_CODATA_INV, color="crimson", ls=":", lw=1.8, label=f"CODATA $\\alpha^{{-1}} = {ALPHA_CODATA_INV:.2f}$")
    ax.set_xscale("log")
    ax.set_xticks(Rs)
    ax.set_xticklabels([str(r) for r in Rs])
    ax.set_xlabel("Boundary Radius $R / d$")
    ax.set_ylabel("Implied $\\alpha_{2022}^{-1}$ (with $p_i/p_d = 1/2$)")
    ax.set_title("D. Measure Dependence of 2022 Estimator $\\alpha^{-1}(\\kappa, R/d)$ (95% CIs)")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=8)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_fig2_tether_cones_measure_sweep(
    data: Dict[str, Any],
    arrays: Dict[str, np.ndarray],
    out_path: Path,
) -> None:
    """Fig 2: Empirical tether-cone P(vartheta, phi), measured sigma^2(kappa, R/d) vs pi^2/16, and 2026 1/alpha_0."""
    _setup_style()
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.4))
    fig.suptitle(
        "Module 1 (2026 Tether-Cone Model): Empirical Angular PDFs, $\\sigma^2(\\kappa, R/d)$ vs. $\\pi^2/16$, and Measure Dependence",
        fontsize=12.5, fontweight="bold", y=0.98,
    )

    sigma2_schiller = (math.pi ** 2) / 16.0  # 0.616850275

    # Panel A: Empirical 2D angular density (vartheta, phi) at R/d = 20, kappa = 2.0 (shell r = 0.5*R)
    ax = axes[0, 0]
    vt = arrays.get("R20_k2_vt")
    ph = arrays.get("R20_k2_ph")
    if vt is not None and ph is not None:
        hb = ax.hist2d(vt, ph, bins=50, range=[[-1.5, 1.5], [-1.5, 1.5]], density=True, cmap="viridis")
        fig.colorbar(hb[3], ax=ax, label="Density $P(\\vartheta, \\phi)$")
        # Overlay Schiller's pi/4 sigma circle and empirical 1-sigma circle
        ang = np.linspace(0, 2 * math.pi, 200)
        sig_sch = math.pi / 4.0
        ax.plot(sig_sch * np.cos(ang), sig_sch * np.sin(ang), "w--", lw=1.8, label="Schiller $\\sigma = \\pi/4$ ($45^\\circ$)")
        cell_ref = data["module1_primary"]["R20_k2"]
        sh_ref = cell_ref["est_2026_by_shell"][cell_ref["ref_shell_key"]]
        sig_emp = math.sqrt(sh_ref["sigma2_eff_polar"])
        ax.plot(sig_emp * np.cos(ang), sig_emp * np.sin(ang), "r-", lw=1.8, label=f"Empirical $\\sigma_{{\\rm eff}} = {sig_emp:.2f}$ rad")
    ax.set_xlabel("Tangent Plane Deviation $\\vartheta$ (rad)")
    ax.set_ylabel("Tangent Plane Deviation $\\phi$ (rad)")
    ax.set_title("A. Empirical 6-Tether Angular Distribution ($R/d=20, \\kappa=2, r=0.5R$)")
    ax.set_aspect("equal")
    ax.legend(loc="upper right", frameon=True, framealpha=0.88)

    # Panel B: Measured sigma^2(kappa, R/d) vs Schiller's pi^2/16 (plus cone-sliding & nu_e controls!)
    ax = axes[0, 1]
    Rs = [5, 10, 20, 40]
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
    for idx, kappa in enumerate([0.0, 0.5, 2.0, 5.0]):
        ys, lo_e, hi_e = [], [], []
        for R in Rs:
            c_cell = data["module1_primary"][f"R{R}_k{kappa:g}"]
            sh = c_cell["est_2026_by_shell"][c_cell["ref_shell_key"]]
            v = sh["sigma2_eff_polar"]
            ci = sh["sigma2_eff_ci95"]
            ys.append(v)
            lo_e.append(max(0.0, v - ci[0]))
            hi_e.append(max(0.0, ci[1] - v))
        ax.errorbar(
            Rs, ys, yerr=[lo_e, hi_e], marker="o", lw=1.8, capsize=3.5,
            color=colors[idx], label=f"$e^-$ pinned, $\\kappa={kappa:g}$",
        )
    # Plot controls at R = 10
    if "cone_slide" in data["module1_controls"]:
        c_cs = data["module1_controls"]["cone_slide"]
        sh_cs = c_cs["est_2026_by_shell"][c_cs["ref_shell_key"]]
        ax.scatter([10.5], [sh_cs["sigma2_eff_polar"]], marker="s", s=70, color="purple", zorder=6,
                   label=f"$e^-$ cone-sliding ($R=10, \\kappa=2$): {sh_cs['sigma2_eff_polar']:.3f}")
    if "neutrino" in data["module1_controls"]:
        c_nu = data["module1_controls"]["neutrino"]
        sh_nu = c_nu["est_2026_by_shell"][c_nu["ref_shell_key"]]
        ax.scatter([9.5], [sh_nu["sigma2_eff_polar"]], marker="^", s=70, color="#333333", zorder=6,
                   label=f"$\\nu_e$ achiral null ($R=10, \\kappa=2$): {sh_nu['sigma2_eff_polar']:.3f}")
    ax.axhline(sigma2_schiller, color="crimson", ls="--", lw=2.0, label=f"Schiller assumed $\\sigma^2 = \\pi^2/16 = {sigma2_schiller:.4f}$")
    ax.set_xscale("log")
    ax.set_xticks(Rs)
    ax.set_xticklabels([str(r) for r in Rs])
    ax.set_xlabel("Boundary Radius $R / d$")
    ax.set_ylabel("Effective Tether-Cone Variance $\\sigma^2_{\\rm eff} = \\frac{1}{2}\\langle\\theta^2\\rangle$ (rad$^2$)")
    ax.set_title("B. Empirical $\\sigma^2(\\kappa, R/d)$ at $r=0.5R$ vs. Schiller's $\\pi^2/16$")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=7.8)

    # Panel C: Shell-radius dependence r/R in {0.25, 0.50, 0.75} at R/d = 20
    ax = axes[1, 0]
    for idx, kappa in enumerate([0.0, 0.5, 2.0, 5.0]):
        cell = data["module1_primary"][f"R20_k{kappa:g}"]
        r_vals = cell["shells"]
        fracs = [rv / cell["meta"]["R"] for rv in r_vals]
        ys = [cell["est_2026_by_shell"][f"{rv:.2f}"]["sigma2_eff_polar"] for rv in r_vals]
        ax.plot(fracs, ys, marker="o", lw=1.8, color=colors[idx], label=f"$\\kappa={kappa:g}$")
    ax.axhline(sigma2_schiller, color="crimson", ls="--", lw=1.8, label="$\\pi^2/16 = 0.6169$")
    ax.set_xticks([0.125, 0.25, 0.50, 0.75])
    ax.set_xlabel("Measurement Shell Radius $r / R$")
    ax.set_ylabel("Effective Tether-Cone Variance $\\sigma^2_{\\rm eff}$ (rad$^2$)")
    ax.set_title("C. Radial Shell Dependence of $\\sigma^2(r/R)$ at $R/d = 20$ (Non-Invariance)")
    ax.legend(loc="best", frameon=True, framealpha=0.9)

    # Panel D: 2026 1/alpha_0 across kappa at R/d = 20 (signed vs truncated vs clamped vs Schiller 137)
    ax = axes[1, 1]
    kappas = [0.0, 0.5, 2.0, 5.0]
    x = np.arange(len(kappas))
    w = 0.25
    vals_signed, vals_trunc, vals_clamp = [], [], []
    err_s, err_t, err_c = [], [], []
    for k in kappas:
        c_cell = data["module1_primary"][f"R20_k{k:g}"]
        sh = c_cell["est_2026_by_shell"][c_cell["ref_shell_key"]]
        vs = min(sh["inv_alpha0_signed"], 1e4)
        vt_v = min(sh["inv_alpha0_trunc"], 1e4)
        vc = min(sh["inv_alpha0_clamp"], 1e4)
        vals_signed.append(vs)
        vals_trunc.append(vt_v)
        vals_clamp.append(vc)
        err_s.append([max(0.0, vs - sh["inv_alpha0_signed_ci95"][0]), max(0.0, min(1e4, sh["inv_alpha0_signed_ci95"][1]) - vs)])
        err_t.append([max(0.0, vt_v - sh["inv_alpha0_trunc_ci95"][0]), max(0.0, min(1e4, sh["inv_alpha0_trunc_ci95"][1]) - vt_v)])
        err_c.append([max(0.0, vc - sh["inv_alpha0_clamp_ci95"][0]), max(0.0, min(1e4, sh["inv_alpha0_clamp_ci95"][1]) - vc)])

    ax.bar(x - w, vals_signed, width=w, color="#1f77b4", label="Signed $\\langle\\cos\\vartheta\\cos\\phi\\rangle^{-2}$", yerr=np.array(err_s).T, capsize=3)
    ax.bar(x, vals_trunc, width=w, color="#ff7f0e", label="Truncated $|\\vartheta|,|\\phi|\\leq\\pi/2$", yerr=np.array(err_t).T, capsize=3)
    ax.bar(x + w, vals_clamp, width=w, color="#2ca02c", label="Clamped $\\max(0,\\cos\\vartheta\\cos\\phi)$", yerr=np.array(err_c).T, capsize=3)
    ax.axhline(ALPHA_CODATA_INV, color="crimson", ls="--", lw=1.8, label=f"CODATA $\\alpha^{{-1}} = {ALPHA_CODATA_INV:.2f}$")
    ref26 = eval_2026_gaussian_cone(math.pi / 4.0, mode="signed")[2]
    ax.axhline(ref26, color="black", ls=":", lw=1.8, label=f"Schiller 2026 ($\\sigma=\\pi/4$): {ref26:.1f}")
    ax.set_xticks(x)
    ax.set_xticklabels([f"$\\kappa={k:g}$" for k in kappas])
    ax.set_ylabel("Bare Inverse Coupling $\\alpha_0^{-1}$ (log scale)")
    ax.set_yscale("log")
    ax.set_title("D. 2026 Bare $\\alpha_0^{-1}$ ($R/d=20, r=0.5R$): $\\kappa$ & Prescription")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=7.8)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_fig3_clasp_ratio_pi_pd(
    data: Dict[str, Any],
    out_path: Path,
) -> None:
    """Fig 3: Module 2 p_i(delta)/p_d(delta) curve, (beta, gamma) heatmap, sensitivity, and integrated 1/alpha."""
    _setup_style()
    m2 = data["module2_clasp"]
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2))
    fig.suptitle(
        "Module 2 (3D Hard-Tube Steric Clasp MC): Empirical $p_i(\\delta)/p_d(\\delta)$ vs. Schiller's $0.5 \\pm 0.1$ Assumption",
        fontsize=12.5, fontweight="bold", y=0.98,
    )

    # Panel A: p_i(delta)/p_d(delta) vs delta (static sector, dynamic sector, dynamic topo, curved core, tan^2, Schiller 0.5)
    ax = axes[0, 0]
    deltas_deg = np.array(m2["deltas_deg"], dtype=float)
    st_sec = np.array([r["ratio_sector"] for r in m2["static_sweep"]])
    st_se = np.array([r["se_ratio_sector"] for r in m2["static_sweep"]])
    dy_sec = np.array([r["ratio_sector"] for r in m2["dynamic_sweep"]])
    dy_sec_se = np.array([r["se_ratio_sector"] for r in m2["dynamic_sweep"]])
    dy_top = np.array([r["ratio_topo"] for r in m2["dynamic_sweep"]])
    dy_top_se = np.array([r["se_ratio_topo"] for r in m2["dynamic_sweep"]])

    d_dense = np.linspace(5.0, 90.0, 200)
    ax.axhspan(0.4, 0.6, color="gold", alpha=0.28, label="Schiller claimed $p_i/p_d = 0.5 \\pm 0.1$")
    ax.axhline(0.5, color="darkgoldenrod", ls="--", lw=1.6)
    ax.axhline(1.0, color="gray", ls=":", lw=1.2, label="Exact $\\delta=90^\\circ$ symmetry ($R=1$)")
    ax.plot(d_dense, np.tan(np.radians(d_dense) / 2.0) ** 2, "k-.", lw=1.5, label="$\\tan^2(\\delta/2)$")
    ax.plot(d_dense, np.tan(np.radians(d_dense) / 2.0), color="teal", ls=":", lw=1.5, label="$\\tan(\\delta/2)$")

    ax.errorbar(deltas_deg, st_sec, yerr=1.96 * st_se, marker="o", lw=2.0, capsize=3.5, color="#1f77b4",
                label="Method A: Static 3D clasp volume (sector)")
    ax.errorbar(deltas_deg, dy_sec, yerr=1.96 * dy_sec_se, marker="s", lw=1.7, capsize=3.5, color="#d62728",
                label="Method B: Dynamic trajectories (approach sector)")
    ax.errorbar(deltas_deg, dy_top, yerr=1.96 * dy_top_se, marker="^", lw=1.5, capsize=3.5, color="#2ca02c",
                label="Method B: Dynamic $\\Delta L_{12}$ untwist vs over-twist")

    if m2.get("curved_core_cutouts"):
        c_deg = [r["delta_deg"] for r in m2["curved_core_cutouts"]]
        c_rat = [r["ratio_sector"] for r in m2["curved_core_cutouts"]]
        ax.scatter(c_deg, c_rat, marker="D", s=40, color="purple", alpha=0.85, zorder=6,
                   label="Curved Module 1 electron core cutouts (3-strand)")

    ax.set_xlabel("Local Crossing Angle $\\delta$ (degrees)")
    ax.set_ylabel("Clasp Ratio $R(\\delta) = p_i(\\delta) / p_d(\\delta)$")
    ax.set_title("A. $p_i(\\delta)/p_d(\\delta)$ Across $\\delta \\in [15^\\circ, 90^\\circ]$ (95% CIs)")
    ax.set_xlim(10, 94)
    ax.set_ylim(-0.02, 1.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=7.6)

    # Panel B: (beta, gamma) angular clasp accessibility heatmap at delta = 45 deg
    ax = axes[0, 1]
    # Find index closest to 45 deg
    idx45 = int(np.argmin(np.abs(deltas_deg - 45.0)))
    st45 = m2["static_sweep"][idx45]
    vol_d = np.array(st45["vol_sector_d_grid"])
    vol_i = np.array(st45["vol_sector_i_grid"])
    betas_deg = np.degrees(np.array(st45["betas"]))
    gammas_deg = np.degrees(np.array(st45["gammas"]))
    # Signed net accessibility: (V_d - V_i) / max(|V_d + V_i|)
    net_map = vol_d - vol_i
    im = ax.pcolormesh(betas_deg, gammas_deg, net_map, shading="auto", cmap="RdBu_r", vmin=-np.max(np.abs(net_map)), vmax=np.max(np.abs(net_map)))
    fig.colorbar(im, ax=ax, label="Net Clasp Accessibility $V_d - V_i$ (blue: $p_i$, red: $p_d$)")
    # Mark strand tangent azimuths +/- delta/2 (and +180) inside the plot's beta range
    bmin, bmax = float(np.min(betas_deg)), float(np.max(betas_deg))
    for a_deg in [-157.5, -22.5, 22.5, 157.5, 202.5, 337.5]:
        if bmin <= a_deg <= bmax:
            ax.axvline(a_deg, color="black", ls="--", lw=1.0, alpha=0.65)
    ax.set_xlabel("Incoming Photon Azimuth $\\beta$ (degrees)")
    ax.set_ylabel("Incoming Photon Elevation $\\gamma$ (degrees)")
    ax.set_title(f"B. Angular Clasp Map $(\\beta, \\gamma)$ at $\\delta = 45^\\circ$ ($R_{{\\rm static}}={st45['ratio_sector']:.3f}$)")

    # Panel C: Sensitivity to separation s/d and photon radius R_gamma/d
    ax = axes[1, 0]
    s_keys = sorted(m2["sep_sweep"].keys(), key=float)
    s_vals = [float(k) for k in s_keys]
    s_r45 = [m2["sep_sweep"][k]["delta45_ratio_sector"] for k in s_keys]
    s_r90 = [m2["sep_sweep"][k]["delta90_ratio_sector"] for k in s_keys]
    ax.plot(s_vals, s_r45, "o-", color="#1f77b4", lw=1.8, label="$\\delta=45^\\circ$ vs $s/d$ ($R_\\gamma=2.5d$)")
    ax.plot(s_vals, s_r90, "o--", color="#1f77b4", lw=1.4, alpha=0.7, label="$\\delta=90^\\circ$ vs $s/d$ (exact $=1$)")

    ax2 = ax.twiny()
    rg_keys = sorted(m2["rgamma_sweep"].keys(), key=float)
    rg_vals = [float(k) for k in rg_keys]
    rg_r45 = [m2["rgamma_sweep"][k]["delta45_ratio_sector"] for k in rg_keys]
    rg_r90 = [m2["rgamma_sweep"][k]["delta90_ratio_sector"] for k in rg_keys]
    ax2.plot(rg_vals, rg_r45, "s-", color="#d62728", lw=1.8, label="$\\delta=45^\\circ$ vs $R_\\gamma/d$ ($s=1.25d$)")
    ax2.plot(rg_vals, rg_r90, "s--", color="#d62728", lw=1.4, alpha=0.7, label="$\\delta=90^\\circ$ vs $R_\\gamma/d$")
    ax.axhspan(0.4, 0.6, color="gold", alpha=0.22)
    ax.set_xlabel("Core Separation $s / d$ (blue circles)", color="#1f77b4")
    ax2.set_xlabel("Photon Loop Radius $R_\\gamma / d$ (red squares)", color="#d62728")
    ax.set_ylabel("Static Clasp Ratio $p_i / p_d$")
    ax.set_ylim(0.15, 1.15)
    ax.set_title("C. Robustness of $p_i/p_d$ Across $s/d$ and $R_\\gamma/d$")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center right", frameon=True, framealpha=0.9, fontsize=7.6)

    # Panel D: Integrated 1/alpha from empirical R(delta) vs Schiller 2021, 2022, and CODATA
    ax = axes[1, 1]
    a21 = exact_2021_closed_form()[1]
    a22 = exact_2022_closed_form()[1]
    ia = m2["integrated_alpha"]
    ic_st = ia["static_sector"]
    ic_dy_sec = ia["dynamic_sector"]
    ic_dy_top = ia["dynamic_topo"]

    labels = [
        "Schiller 2021\n($p_i=0$)",
        "Schiller 2022\n($p_i/p_d=0.5$)",
        "Static $R(\\delta)$\n+ $\\sin\\delta$",
        "Static $R(\\delta)$\n+ Mod.1 $P(\\delta)$",
        "Dyn. sector\n+ Mod.1 $P(\\delta)$",
        "Dyn. $\\Delta L_{12}$\n+ Mod.1 $P(\\delta)$",
    ]
    vals = [
        a21,
        a22,
        ic_st["inv_alpha_sin_delta"],
        ic_st.get("inv_alpha_emp_delta", ic_st["inv_alpha_sin_delta"]),
        ic_dy_sec.get("inv_alpha_emp_delta", ic_dy_sec["inv_alpha_sin_delta"]),
        ic_dy_top.get("inv_alpha_emp_delta", ic_dy_top["inv_alpha_sin_delta"]),
    ]
    bar_colors = ["#888888", "#d4a017", "#1f77b4", "#17becf", "#d62728", "#2ca02c"]
    bars = ax.bar(np.arange(len(labels)), vals, color=bar_colors, width=0.62)
    ax.axhline(ALPHA_CODATA_INV, color="crimson", ls="--", lw=2.0, label=f"CODATA $\\alpha^{{-1}} = {ALPHA_CODATA_INV:.2f}$")
    ax.set_yscale("log")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.12, f"{v:.0f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Resulting Inverse Coupling $\\alpha^{-1}$ (log scale)")
    ax.set_ylim(10.0, max(vals) * 2.5)
    ax.set_title("D. Integrated $\\alpha^{-1}$ Substituting Empirical $p_i(\\delta)/p_d(\\delta)$")
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_fig4_lorentz_boost_running(
    data: Dict[str, Any],
    out_path: Path,
) -> None:
    """Fig 4: Module 3 alpha^{-1}(gamma_L) and Delta alpha^{-1}(gamma_L) vs exact 1-loop QED running."""
    _setup_style()
    m3 = data["module3_lorentz"]
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2))
    fig.suptitle(
        "Module 3 (Lorentz-Boost Running Test): Geometric Contraction Saturation vs. 1-Loop QED Logarithmic Running",
        fontsize=12.5, fontweight="bold", y=0.98,
    )

    gammas = np.array(m3["gammas_full"], dtype=float)
    mask_main = gammas <= 1005.0
    g_main = gammas[mask_main]
    qed_exact = np.array(m3["qed_1loop_exact_delta_inv_alpha"], dtype=float)[mask_main]
    qed_asym = np.array(m3["qed_1loop_asymptotic_delta_inv_alpha"], dtype=float)[mask_main]

    # Panel A: Delta(alpha^{-1})(gamma_L) for 2026 Gaussian plug-in across 3 boost orientations vs 1-loop QED
    ax = axes[0, 0]
    ax.plot(g_main, qed_exact, "k-", lw=2.5, label="Exact 1-loop QED Uehling $\\Delta\\alpha^{-1}(\\gamma_L)$")
    ax.plot(g_main, qed_asym, "k--", lw=1.4, alpha=0.7, label="Asymptotic QED $-\\frac{2}{3\\pi}(\\ln\\gamma_L - \\frac{5}{6})$")
    ori_styles = [
        ("isotropic_50", "50-dir Isotropic Avg (2026 Gauss)", "#1f77b4", "o-"),
        ("z_axis", "Boost along $\\hat{z}$ (2026 Gauss)", "#d62728", "s-"),
        ("c3_axis", "Boost along $(1,1,1)/\\sqrt{3}$ (2026 Gauss)", "#2ca02c", "^-"),
    ]
    for key, label, col, sty in ori_styles:
        rows = m3["kinematic"][key]
        inv_a = np.array([r["inv_alpha0_gauss_plugin"] for r in rows])[mask_main]
        delta_a = inv_a - inv_a[0]
        ax.plot(g_main, delta_a, sty, color=col, lw=1.8, ms=5, label=label)
    # Also overlay isotropic 2022 crossing-angle running
    rows_iso = m3["kinematic"]["isotropic_50"]
    inv_22 = np.array([r["inv_alpha_2022"] for r in rows_iso])[mask_main]
    ax.plot(g_main, inv_22 - inv_22[0], "d:", color="purple", lw=1.8, ms=5, label="50-dir Isotropic Avg (2022 $P(\\delta)$)")

    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("Lorentz Boost Factor $\\gamma_L = E / m_e c^2$")
    ax.set_ylabel("$\\Delta\\alpha^{-1}(\\gamma_L) = \\alpha^{-1}(\\gamma_L) - \\alpha^{-1}(1)$")
    ax.set_title("A. Running Shift $\\Delta\\alpha^{-1}(\\gamma_L)$ vs. Exact 1-Loop QED")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=7.8)

    # Panel B: Model fit comparison on isotropic 2026 running: Power-law saturation A(1 - gamma^{-p}) vs Log a*ln(gamma)
    ax = axes[0, 1]
    inv_iso = np.array([r["inv_alpha0_gauss_plugin"] for r in rows_iso])[mask_main]
    y_iso = inv_iso - inv_iso[0]
    fit = m3["fits"]["isotropic_50_2026_gauss"]
    g_dense = np.logspace(0, 3, 300)
    ax.plot(g_main, y_iso, "o", color="#1f77b4", ms=6.5, label="Strand sim (isotropic 2026)")
    y_sat = fit["sat_amplitude_A"] * (1.0 - np.power(g_dense, -fit["sat_exponent_p"]))
    y_log = fit["log_slope_a"] * np.log(g_dense)
    ax.plot(
        g_dense, y_sat, "-", color="#d62728", lw=2.0,
        label=f"Power-law sat. $A(1-\\gamma_L^{{-p}})$: $p={fit['sat_exponent_p']:.2f}$, $R^2={fit['sat_r2']:.4f}$",
    )
    ax.plot(
        g_dense, y_log, "--", color="#2ca02c", lw=1.8,
        label=f"Log fit $a\\ln\\gamma_L$: $R^2={fit['log_r2']:.4f}$",
    )
    ax.plot(g_main, qed_exact, "k-", lw=1.8, alpha=0.75, label="Exact 1-loop QED")
    # Annotate asymptotic plateau at gamma_L = 10^5
    y_1e5 = rows_iso[-1]["inv_alpha0_gauss_plugin"] - inv_iso[0]
    ax.axhline(y_1e5, color="crimson", ls=":", lw=1.4, label=f"Flat plateau at $\\gamma_L=10^5$: $\\Delta\\alpha^{{-1}}={y_1e5:+.2f}$")
    ax.set_xscale("log")
    ax.set_xlabel("Lorentz Boost Factor $\\gamma_L$")
    ax.set_ylabel("$\\Delta\\alpha^{-1}(\\gamma_L)$")
    ax.set_title("B. Scaling Diagnosis: Saturation ($\\propto 1-\\gamma_L^{-p}$) vs. Logarithmic Running")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=7.8)

    # Panel C: Anisotropic cone variance components sigma_par^2, sigma_perp^2, sigma_eff^2 vs gamma_L (z-axis & isotropic)
    ax = axes[1, 0]
    rows_z = m3["kinematic"]["z_axis"]
    s_par_z = np.array([r["sigma2_parallel"] for r in rows_z])[mask_main]
    s_perp_z = np.array([r["sigma2_transverse"] for r in rows_z])[mask_main]
    s_eff_iso = np.array([r["sigma2_eff"] for r in rows_iso])[mask_main]
    ax.plot(g_main, s_eff_iso, "o-", color="#1f77b4", lw=2.0, label="Isotropic $\\sigma^2_{\\rm eff}(\\gamma_L)$")
    ax.plot(g_main, s_par_z, "s--", color="#d62728", lw=1.7, label="$\\hat{z}$-boost $\\sigma^2_\\parallel(\\gamma_L)$ (along boost)")
    ax.plot(g_main, s_perp_z, "^--", color="#2ca02c", lw=1.7, label="$\\hat{z}$-boost $\\sigma^2_\\perp(\\gamma_L)$ (transverse)")
    ax.axhline((math.pi ** 2) / 16.0, color="gray", ls=":", lw=1.3, label="$\\pi^2/16 = 0.617$")
    ax.set_xscale("log")
    ax.set_xlabel("Lorentz Boost Factor $\\gamma_L$")
    ax.set_ylabel("Tether-Cone Variance $\\sigma^2$ (rad$^2$)")
    ax.set_title("C. Kinematic Flattening of Tether-Cone Variance Components")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=8)

    # Panel D: Sterically re-equilibrated oblate-boundary MCMC (gamma_L = 1, 2, 5, 10) vs kinematic z-boost & QED
    ax = axes[1, 1]
    ob = m3["oblate_reequilibrated"]
    g_ob = np.array([r["gamma_L"] for r in ob], dtype=float)
    a26_ob = np.array([r["inv_alpha0_gauss_plugin"] for r in ob], dtype=float)
    a22_ob = np.array([r["inv_alpha_2022"] for r in ob], dtype=float)
    d26_ob = a26_ob - a26_ob[0]
    d22_ob = a22_ob - a22_ob[0]

    # Kinematic z-boost interpolated at same gamma_L <= 10
    mask10 = g_main <= 10.5
    inv_z_26 = np.array([r["inv_alpha0_gauss_plugin"] for r in rows_z])[mask_main][mask10]
    ax.plot(g_main[mask10], qed_exact[mask10], "k-", lw=2.2, label="Exact 1-loop QED")
    ax.plot(g_main[mask10], inv_z_26 - inv_z_26[0], "s--", color="#d62728", lw=1.7, label="Kinematic $\\hat{z}$-contraction (2026)")
    ax.plot(g_ob, d26_ob, "o-", color="#1f77b4", lw=2.2, ms=7, label="Re-equilibrated oblate MCMC (2026 Gauss)")
    ax.plot(g_ob, d22_ob, "^-", color="purple", lw=1.8, ms=6.5, label="Re-equilibrated oblate MCMC (2022 $P(\\delta)$)")
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("Oblate Contraction Factor $\\gamma_L$")
    ax.set_ylabel("$\\Delta\\alpha^{-1}(\\gamma_L) = \\alpha^{-1}(\\gamma_L) - \\alpha^{-1}(1)$")
    ax.set_title("D. Sterically Re-Equilibrated Oblate-Spheroid MCMC ($R/d=20, \\kappa=2$)")
    ax.legend(loc="best", frameon=True, framealpha=0.9, fontsize=8)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def generate_all_phase1_figures(
    results_data: Dict[str, Any],
    arrays: Dict[str, np.ndarray],
    media_dir: Path,
) -> Dict[str, str]:
    """Generate all four Phase 1 PNG figures and return their absolute file paths."""
    media_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "fig1": media_dir / "fig1_crossing_angles_and_separations.png",
        "fig2": media_dir / "fig2_tether_cones_measure_sweep.png",
        "fig3": media_dir / "fig3_clasp_ratio_pi_pd.png",
        "fig4": media_dir / "fig4_lorentz_boost_running.png",
    }
    plot_fig1_crossing_angles_and_separations(results_data, arrays, paths["fig1"])
    plot_fig2_tether_cones_measure_sweep(results_data, arrays, paths["fig2"])
    plot_fig3_clasp_ratio_pi_pd(results_data, paths["fig3"])
    plot_fig4_lorentz_boost_running(results_data, paths["fig4"])
    return {k: str(v.resolve()) for k, v in paths.items()}
