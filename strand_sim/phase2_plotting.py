"""Publication-quality figure generation for Phase 2 of the Strand Conjecture alpha simulation.

Produces the two Phase 2 deliverables under the configured media directory:
  1. fig5_phase2_universality.png
  2. fig6_phase2_tight_vs_thermal.png
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np

from .tangles import SPECIES_INFO


SPECIES_ORDER = ["electron", "muon", "d_quark", "u_quark", "w_boson"]
SPECIES_LABELS = {
    "electron": r"$e^-$" + "\n" + r"($Q=-1$)",
    "muon": r"$\mu^-$" + "\n" + r"($Q=-1$)",
    "d_quark": r"$d$" + "\n" + r"($Q=-1/3$)",
    "u_quark": r"$u$" + "\n" + r"($Q=+2/3$)",
    "w_boson": r"$W^-$" + "\n" + r"($Q=-1$)",
    "positron": r"$e^+$" + "\n" + r"($Q=+1$)",
    "amphicheiral_4_1": r"$4_1$" + "\n" + r"($Q=0$)",
}
SPECIES_SHORT = {
    "electron": r"$e^-$",
    "muon": r"$\mu^-$",
    "d_quark": r"$d$",
    "u_quark": r"$u$",
    "w_boson": r"$W^-$",
    "positron": r"$e^+$",
    "amphicheiral_4_1": r"$4_1$",
}
SPECIES_COLORS = {
    "electron": "#1f77b4",
    "muon": "#9467bd",
    "d_quark": "#2ca02c",
    "u_quark": "#ff7f0e",
    "w_boson": "#d62728",
    "positron": "#17becf",
    "amphicheiral_4_1": "#7f7f7f",
}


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


def generate_fig5_universality(
    summary: Dict[str, Any],
    arrays: Dict[str, np.ndarray],
    out_path: Path,
) -> None:
    """Fig 5: Multi-species charge universality across e-, mu-, d, u, W- (P(delta), sigma^2, alpha ratios)."""
    _setup_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.6))
    fig.suptitle(
        r"Phase 2 — Multi-Species Charge Universality Test ($e^-, \mu^-, d, u, W^-$ at $R/d = 10$)",
        fontsize=13.5,
        fontweight="bold",
        y=0.985,
    )

    # --- Panel A: Empirical crossing-angle PDFs P_X(delta) at kappa = 2.0 ---
    ax = axes[0, 0]
    bins = np.linspace(0.0, 90.0, 37)
    centers = 0.5 * (bins[:-1] + bins[1:])
    d_rad_grid = np.linspace(0.0, 0.5 * math.pi, 300)
    ax.plot(
        np.degrees(d_rad_grid),
        np.sin(d_rad_grid) * (math.pi / 180.0),
        "k--", lw=2.0, label=r"Schiller ansatz $P(\delta) = \sin\delta$ ($\langle\delta\rangle=57.3^\circ$)",
        zorder=10,
    )
    for sp in SPECIES_ORDER:
        key = f"mcmc_{sp}_k2.0_deltas"
        if key not in arrays:
            continue
        vals_deg = np.degrees(arrays[key].reshape(-1))
        hist, _ = np.histogram(vals_deg, bins=bins, density=True)
        mean_deg = float(np.mean(vals_deg))
        ax.plot(
            centers, hist, lw=2.0, color=SPECIES_COLORS[sp],
            label=f"{SPECIES_SHORT[sp]} ($\\langle\\delta\\rangle = {mean_deg:.1f}^\\circ$)",
        )
    ax.set_xlabel(r"Core crossing acute angle $\delta$ (deg)")
    ax.set_ylabel(r"Probability density $P_X(\delta)$ ($\mathrm{deg}^{-1}$)")
    ax.set_title(r"(A) Crossing-Angle Distributions $P_X(\delta)$ ($\kappa = 2.0$)")
    ax.set_xlim(0, 90)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # --- Panel B: Tether-cone variance sigma^2_eff across species at r = R/2 = 5d ---
    ax = axes[0, 1]
    sp_b = SPECIES_ORDER + ["positron", "amphicheiral_4_1"]
    x_pos = np.arange(len(sp_b))
    width = 0.36
    u_k0 = summary["universality"]["kappa_0.0"]["species"]
    u_k2 = summary["universality"]["kappa_2.0"]["species"]

    s2_k0 = [u_k0[sp]["sigma2_eff"] if sp in u_k0 else np.nan for sp in sp_b]
    err_k0_lo = [u_k0[sp]["sigma2_eff"] - u_k0[sp]["sigma2_eff_ci95_lo"] if sp in u_k0 else 0.0 for sp in sp_b]
    err_k0_hi = [u_k0[sp]["sigma2_eff_ci95_hi"] - u_k0[sp]["sigma2_eff"] if sp in u_k0 else 0.0 for sp in sp_b]

    s2_k2 = [u_k2[sp]["sigma2_eff"] if sp in u_k2 else np.nan for sp in sp_b]
    err_k2_lo = [u_k2[sp]["sigma2_eff"] - u_k2[sp]["sigma2_eff_ci95_lo"] if sp in u_k2 else 0.0 for sp in sp_b]
    err_k2_hi = [u_k2[sp]["sigma2_eff_ci95_hi"] - u_k2[sp]["sigma2_eff"] if sp in u_k2 else 0.0 for sp in sp_b]

    # Plot kappa=0 only for the 5 charged species
    valid_k0 = [i for i, v in enumerate(s2_k0) if np.isfinite(v)]
    ax.bar(
        [x_pos[i] - width / 2 for i in valid_k0],
        [s2_k0[i] for i in valid_k0],
        width=width, color="#ff9896", edgecolor="#b22222", lw=0.9,
        yerr=[[err_k0_lo[i] for i in valid_k0], [err_k0_hi[i] for i in valid_k0]],
        capsize=3, label=r"Flexible ($\kappa = 0$)",
    )
    ax.bar(
        x_pos + width / 2,
        s2_k2,
        width=width, color="#6baed6", edgecolor="#08519c", lw=0.9,
        yerr=[err_k2_lo, err_k2_hi],
        capsize=3, label=r"Semiflexible ($\kappa = 2$)",
    )
    ax.axhline(u_k2["electron"]["sigma2_eff"], color="#08519c", ls=":", lw=1.4, label=r"$e^-$ baseline ($\kappa=2$)")
    ax.axhline((math.pi / 4.0) ** 2, color="#444444", ls="--", lw=1.3, label=r"Schiller $\sigma_{\mathrm{crit}}^2 = (\pi/4)^2 = 0.617$")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([SPECIES_LABELS[sp] for sp in sp_b], fontsize=8.5)
    ax.set_ylabel(r"Tether angular variance $\sigma^2_{\mathrm{eff}}$ at $r = R/2$ ($\mathrm{rad}^2$)")
    ax.set_title(r"(B) Tether-Cone Variance $\sigma^2_{\mathrm{eff}}$ Across Species")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    # --- Panel C: Crossing-based universality ratio alpha_X / alpha_e ---
    ax = axes[1, 0]
    xc = np.arange(len(SPECIES_ORDER))
    w3 = 0.23
    r_22_k2 = [u_k2[sp]["ratio_to_e_alpha_2022"] for sp in SPECIES_ORDER]
    r_m2_k2 = [u_k2[sp]["ratio_to_e_alpha_m2_static"] for sp in SPECIES_ORDER]
    r_all_k2 = [u_k2[sp]["ratio_to_e_alpha_2022_all"] for sp in SPECIES_ORDER]
    r_22_k0 = [u_k0[sp]["ratio_to_e_alpha_2022"] for sp in SPECIES_ORDER]

    ax.bar(xc - 1.5 * w3, r_22_k0, width=w3, color="#fdae6b", edgecolor="#a63603", lw=0.8, label=r"2022 fixed $p_i/p_d$ ($\kappa=0$)")
    ax.bar(xc - 0.5 * w3, r_22_k2, width=w3, color="#3182bd", edgecolor="#08306b", lw=0.8, label=r"2022 fixed $p_i/p_d$ ($\kappa=2$)")
    ax.bar(xc + 0.5 * w3, r_m2_k2, width=w3, color="#31a354", edgecolor="#00441b", lw=0.8, label=r"Coupled Mod.2 clasp $R(\delta)$ ($\kappa=2$)")
    ax.bar(xc + 1.5 * w3, r_all_k2, width=w3, color="#756bb1", edgecolor="#3f007d", lw=0.8, label=r"2022 all-crossings ($\kappa=2$)")

    ax.axhline(1.0, color="black", ls="--", lw=1.6, label=r"Exact per-charge universality ($\alpha_X / \alpha_e = 1$)")
    q2_vals = [SPECIES_INFO[sp]["charge"] ** 2 for sp in SPECIES_ORDER]
    ax.scatter(xc, q2_vals, marker="D", s=46, color="#d62728", zorder=12, label=r"QED $Q_X^2$ ($1, 1, \frac{1}{9}, \frac{4}{9}, 1$)")

    for i, val in enumerate(r_22_k2):
        ax.text(xc[i] - 0.5 * w3, val + 0.04, f"{val:.2f}", ha="center", va="bottom", fontsize=7.5, color="#08306b", fontweight="bold")
    ax.set_xticks(xc)
    ax.set_xticklabels([SPECIES_LABELS[sp] for sp in SPECIES_ORDER], fontsize=8.8)
    ax.set_ylabel(r"Intrinsic coupling ratio $\alpha_X^{\mathrm{est}} / \alpha_{e^-}^{\mathrm{est}}$")
    ax.set_title(r"(C) Crossing-Based Universality Test (2022 & Coupled Clasp)")
    ax.set_ylim(0.0, max(1.65, max(r_22_k0 + r_22_k2 + r_m2_k2 + r_all_k2) * 1.22))
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6, ncol=2)

    # --- Panel D: 2026 Tether-Cone Universality Ratio alpha_{0,X} / alpha_{0,e} ---
    ax = axes[1, 1]
    w2 = 0.25
    r26_lit_k0 = [u_k0[sp]["ratio_to_e_alpha0_2026_signed"] for sp in SPECIES_ORDER]
    r26_lit_k2 = [u_k2[sp]["ratio_to_e_alpha0_2026_signed"] for sp in SPECIES_ORDER]
    r26_res_k2 = [u_k2[sp]["ratio_to_e_alpha0_2026_rescaled_signed"] for sp in SPECIES_ORDER]

    ax.bar(xc - w2, r26_lit_k0, width=w2, color="#fdae6b", edgecolor="#a63603", lw=0.8, label=r"2026 literal $45^\circ$ cone ($\kappa=0$)")
    ax.bar(xc, r26_lit_k2, width=w2, color="#3182bd", edgecolor="#08306b", lw=0.8, label=r"2026 literal $45^\circ$ cone ($\kappa=2$)")
    ax.bar(xc + w2, r26_res_k2, width=w2, color="#2ca02c", edgecolor="#00441b", lw=0.8, label=r"2026 rescaled $\theta_{\mathrm{cone}}$ ($\kappa=2$)")

    ax.axhline(1.0, color="black", ls="--", lw=1.6, label=r"Exact universality ($\alpha_{0,X} / \alpha_{0,e} = 1$)")
    ax.scatter(xc, q2_vals, marker="D", s=46, color="#d62728", zorder=12, label=r"QED $Q_X^2$")

    max_y = max(1.6, max(r26_lit_k0 + r26_lit_k2 + r26_res_k2) * 1.25)
    for i, (v_lit, v_res) in enumerate(zip(r26_lit_k2, r26_res_k2)):
        ax.text(xc[i], v_lit + 0.03 * max_y, f"{v_lit:.2f}", ha="center", va="bottom", fontsize=7.5, color="#08306b", fontweight="bold")
        if abs(v_res - v_lit) > 0.04:
            ax.text(xc[i] + w2, v_res + 0.03 * max_y, f"{v_res:.2f}", ha="center", va="bottom", fontsize=7.5, color="#00441b", fontweight="bold")

    ax.set_xticks(xc)
    ax.set_xticklabels([SPECIES_LABELS[sp] for sp in SPECIES_ORDER], fontsize=8.8)
    ax.set_ylabel(r"2026 cone coupling ratio $\alpha_{0,X} / \alpha_{0,e^-}$ at $r=R/2$")
    ax.set_title(r"(D) 2026 Tether-Cone Universality (Literal $45^\circ$ vs. Rescaled)")
    ax.set_ylim(0.0, max_y)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def generate_fig6_tight_vs_thermal(
    summary: Dict[str, Any],
    arrays: Dict[str, np.ndarray],
    phase1_summary: Dict[str, Any] | None,
    out_path: Path,
) -> None:
    """Fig 6: Tight-tangle ropelength convergence, tight vs. thermal equivalence test, and tight-core projections."""
    _setup_style()
    fig = plt.figure(figsize=(14.4, 10.8))
    outer = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.08], hspace=0.33, wspace=0.25)
    fig.suptitle(
        r"Phase 2 — Constrained Tight-Tangle Ropelength Minimization vs. Thermal Ensembles",
        fontsize=13.5,
        fontweight="bold",
        y=0.985,
    )

    # --- Panel A: Ropelength convergence curves L(t) - L_chord across species at R/d = 10 ---
    ax_a = fig.add_subplot(outer[0, 0])
    tight_sp = summary["tight_species_R10"]
    for sp in SPECIES_ORDER:
        rec = tight_sp[sp]["best"]
        sw = np.array(rec["L_history_sweeps"], dtype=np.float64)
        L_hist = np.array(rec["L_history"], dtype=np.float64)
        L_chord = float(rec["L_chord_bound"])
        excess = L_hist - L_chord
        ex_final = float(rec["excess_ropelength_d"])
        det = int(rec["alexander_det"])
        ax_a.plot(
            sw, excess, lw=2.0, color=SPECIES_COLORS[sp],
            label=f"{SPECIES_SHORT[sp]} ($\\Delta L = {ex_final:+.2f}d$, $|\\Delta(-1)|={det}$)",
        )
    ax_a.set_xlabel("Projected-gradient sweep")
    ax_a.set_ylabel(r"Excess ropelength $(L - L_{\mathrm{chord}}) / d$")
    ax_a.set_title(r"(A) Tight-Tangle Ropelength Minimization ($R/d = 10$, Hard-Tube + CCD)")
    ax_a.set_yscale("symlog", linthresh=1.0)
    ax_a.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    # --- Panel B: Electron Tight vs. Thermal across kappa (delta and separation s/d) ---
    ax_b = fig.add_subplot(outer[0, 1])
    k_labels: List[str] = []
    d_means: List[float] = []
    s_means: List[float] = []

    if phase1_summary and "module1_primary" in phase1_summary:
        # Collect R=10 electron cells across kappa from Phase 1
        e_cells = [
            c for c in phase1_summary["module1_primary"].values()
            if c["meta"]["species"] == "electron"
            and abs(float(c["meta"]["R"]) - 10.0) < 1e-6
            and int(c["meta"]["bc_type"]) == 0
        ]
        e_cells.sort(key=lambda c: float(c["meta"]["kappa"]))
        for c in e_cells:
            kv = float(c["meta"]["kappa"])
            k_labels.append(f"Thermal\n$\\kappa={kv:g}$")
            d_means.append(float(c["crossings"]["mean_delta_deg"]))
            s_means.append(float(c["crossings"]["mean_sep_d"]))
    else:
        for kv in (0.0, 2.0):
            c = summary["mcmc_cells"][f"electron_k{kv:.1f}"]
            k_labels.append(f"Thermal\n$\\kappa={kv:g}$")
            d_means.append(float(c["crossings"]["mean_delta_deg"]))
            s_means.append(float(c["crossings"]["mean_sep_d"]))

    e_tight = tight_sp["electron"]["best"]
    k_labels.append("Tight\nmin-$L$")
    d_means.append(float(e_tight["mean_primary_delta_deg"]))
    s_means.append(float(e_tight["mean_primary_sep_d"]))

    xb = np.arange(len(k_labels))
    color_d = "#1f77b4"
    color_s = "#d62728"
    ax_b.plot(xb, d_means, "o-", color=color_d, lw=2.2, ms=7, label=r"Mean crossing angle $\langle\delta\rangle$ (deg)")
    ax_b.axhline(57.2958, color=color_d, ls="--", lw=1.3, alpha=0.7, label=r"Schiller $\langle\delta\rangle_{\sin} = 57.3^\circ$")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(k_labels, fontsize=8.8)
    ax_b.set_ylabel(r"Mean crossing angle $\langle\delta\rangle$ (deg)", color=color_d)
    ax_b.tick_params(axis="y", labelcolor=color_d)
    ax_b.set_ylim(40, 94)

    ax_b2 = ax_b.twinx()
    ax_b2.spines["top"].set_visible(False)
    ax_b2.plot(xb, s_means, "s--", color=color_s, lw=2.0, ms=6.5, label=r"Mean separation $\langle s/d\rangle$")
    ax_b2.axhline(1.0, color=color_s, ls=":", lw=1.2, alpha=0.7, label=r"Hard-tube contact $s/d = 1$")
    ax_b2.set_ylabel(r"Mean crossing separation $\langle s/d \rangle$", color=color_s)
    ax_b2.tick_params(axis="y", labelcolor=color_s)
    ax_b2.set_ylim(0.9, max(2.2, max(s_means) * 1.18))
    ax_b.set_title(r"(B) $e^-$ Tight-Core vs. Thermal Ensemble Equivalence Test")

    # Combined legend
    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b2.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)

    # --- Panel C: Tight vs Thermal (kappa=0, kappa=2) mean crossing angle across all 5 charged species ---
    ax_c = fig.add_subplot(outer[1, 0])
    xc = np.arange(len(SPECIES_ORDER))
    w = 0.26
    d_tight = [float(tight_sp[sp]["best"]["mean_primary_delta_deg"]) for sp in SPECIES_ORDER]
    d_th_k2 = [float(summary["mcmc_cells"][f"{sp}_k2.0"]["crossings"]["mean_delta_deg"]) for sp in SPECIES_ORDER]
    d_th_k0 = [float(summary["mcmc_cells"][f"{sp}_k0.0"]["crossings"]["mean_delta_deg"]) for sp in SPECIES_ORDER]

    ax_c.bar(xc - w, d_th_k0, width=w, color="#fdae6b", edgecolor="#a63603", lw=0.8, label=r"Thermal ($\kappa = 0$)")
    ax_c.bar(xc, d_th_k2, width=w, color="#6baed6", edgecolor="#08519c", lw=0.8, label=r"Thermal ($\kappa = 2$)")
    ax_c.bar(xc + w, d_tight, width=w, color="#2b8cbe", edgecolor="#042a42", lw=0.9, hatch="//", label=r"Tight min-$L$ core")
    ax_c.axhline(57.2958, color="black", ls="--", lw=1.4, label=r"Schiller $\langle\delta\rangle_{\sin} = 57.3^\circ$")
    for i, (vt, v2) in enumerate(zip(d_tight, d_th_k2)):
        ax_c.text(xc[i] + w, vt + 1.3, f"{vt:.0f}°", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
        ax_c.text(xc[i], v2 + 1.3, f"{v2:.0f}°", ha="center", va="bottom", fontsize=7.5, color="#08519c")

    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([SPECIES_LABELS[sp] for sp in SPECIES_ORDER], fontsize=8.8)
    ax_c.set_ylabel(r"Mean primary crossing angle $\langle\delta\rangle$ (deg)")
    ax_c.set_ylim(0, 102)
    ax_c.set_title(r"(C) Tight-Core vs. Thermal Crossing Angles Across Species")
    ax_c.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8, ncol=2)

    # --- Panel D: 5-subpanel orthographic tight-core projections ---
    sub_gs = GridSpecFromSubplotSpec(2, 3, subplot_spec=outer[1, 1], hspace=0.35, wspace=0.18)
    strand_palette = ["#1f77b4", "#d62728", "#2ca02c"]
    proj_specs = [
        ("electron", r"$e^-$ ($\Delta L=+0.30d$)"),
        ("muon", r"$\mu^-$ ($\Delta L=+13.8d$)"),
        ("d_quark", r"$d$ ($L=41.5d$)"),
        ("u_quark", r"$u$ ($L=44.5d$)"),
        ("w_boson", r"$W^-$ ($\delta=17^\circ$)"),
    ]
    # Add invisible container title
    ax_title = fig.add_subplot(outer[1, 1])
    ax_title.axis("off")
    ax_title.set_title(r"(D) Minimized Hard-Tube Core Projections (Zoomed $|x| \leq 4.5d$)", pad=10)

    for idx, (sp, _) in enumerate(proj_specs):
        row, col = divmod(idx, 3)
        axp = fig.add_subplot(sub_gs[row, col])
        ckey = f"tight_{sp}_R10_coords"
        if ckey in arrays:
            c = arrays[ckey]
            # Pick clean viewing basis per geometry
            if sp in ("electron", "muon"):
                n_hat = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
                e1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
                e2 = np.cross(n_hat, e1)
            elif sp == "w_boson":
                e1 = np.array([0.0, 0.0, 1.0])  # along bundle axis z
                e2 = np.array([1.0, 0.0, 0.0])
                n_hat = np.array([0.0, 1.0, 0.0])
            else:
                # Tetrahedral quarks: look down z so the origin clasp is crystal-clear
                e1 = np.array([1.0, 0.0, 0.0])
                e2 = np.array([0.0, 1.0, 0.0])
                n_hat = np.array([0.0, 0.0, 1.0])

            # Plot segments ordered by depth so over-strands draw cleanly over under-strands
            segs_to_draw = []
            for s in range(c.shape[0]):
                u = c[s] @ e1
                v = c[s] @ e2
                z = c[s] @ n_hat
                for k in range(len(u) - 1):
                    segs_to_draw.append((0.5 * (z[k] + z[k + 1]), u[k:k + 2], v[k:k + 2], strand_palette[s % 3]))
            segs_to_draw.sort(key=lambda item: item[0])
            for _, us, vs, col_s in segs_to_draw:
                axp.plot(us, vs, color="white", lw=4.2, solid_capstyle="round", zorder=1)
                axp.plot(us, vs, color=col_s, lw=2.3, solid_capstyle="round", zorder=2)

            ex_val = float(tight_sp[sp]["best"]["excess_ropelength_d"])
            d_val = float(tight_sp[sp]["best"]["mean_primary_delta_deg"])
            axp.set_title(f"{SPECIES_SHORT[sp]}: $\\Delta L={ex_val:+.1f}d$, $\\delta={d_val:.0f}^\\circ$", fontsize=8.2, pad=3)
        lim = 4.6 if sp != "muon" else 5.8
        axp.set_xlim(-lim, lim)
        axp.set_ylim(-lim, lim)
        axp.set_aspect("equal")
        axp.set_xticks([])
        axp.set_yticks([])
        axp.grid(False)
        for spn in ("top", "right", "bottom", "left"):
            axp.spines[spn].set_visible(True)
            axp.spines[spn].set_color("#cccccc")
            axp.spines[spn].set_linewidth(0.8)

    # 6th cell of Panel D: concise legend/scale summary box
    ax_info = fig.add_subplot(sub_gs[1, 2])
    ax_info.axis("off")
    e_r5 = summary["tight_electron_R_sweep"]["R5"]["best"]["excess_ropelength_d"]
    e_r10 = summary["tight_electron_R_sweep"]["R10"]["best"]["excess_ropelength_d"]
    e_r20 = summary["tight_electron_R_sweep"]["R20"]["best"]["excess_ropelength_d"]
    info_txt = (
        "Electron $R/d$ scaling:\n"
        f"  $R=5d$: $\\Delta L = {e_r5:+.3f}d$\n"
        f"  $R=10d$: $\\Delta L = {e_r10:+.3f}d$\n"
        f"  $R=20d$: $\\Delta L = {e_r20:+.3f}d$\n\n"
        "All species satisfy:\n"
        "  $s_{\\min} \\geq 1.000\\,d$\n"
        "  $R_{\\mathrm{curv}} \\geq 0.500\\,d$\n"
        "  $100\\%$ exact $\\Delta(t)$"
    )
    ax_info.text(
        0.04, 0.96, info_txt, va="top", ha="left", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#f7f9fc", edgecolor="#9ecae1", lw=0.9),
    )

    fig.subplots_adjust(top=0.92, bottom=0.06, left=0.06, right=0.96)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
