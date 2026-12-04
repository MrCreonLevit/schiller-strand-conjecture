"""Phase 2 Verification: Multi-species topologies, tight-tangle minimization invariants, and universality pipeline."""

import math
import numpy as np
import pytest

from strand_sim.geometry import check_config_valid_cpp
from strand_sim.observables import evaluate_2026_from_angles, extract_core_crossings, extract_tether_angles
from strand_sim.phase2 import compute_universality_table, run_phase2_species_cell
from strand_sim.tangles import SPECIES_INFO, init_tangle
from strand_sim.tighten import multi_start_tighten, tighten_tangle
from strand_sim.topology import tangle_linking_and_writhe, verify_tangle_topology


def test_phase2_species_topological_and_geometric_invariants():
    R = 10.0
    expected_det = {
        "electron": 3,
        "muon": 7,
        "d_quark": 3,
        "u_quark": 3,
        "w_boson": 3,
    }
    lsums = {}
    for sp, det_exp in expected_det.items():
        coords, caps = init_tangle(sp, R=R, d=1.0, slack=1.25)
        info = SPECIES_INFO[sp]
        assert coords.shape[0] == info["n_strands"]
        assert caps.shape == (info["n_strands"], 2, 3)

        code = check_config_valid_cpp(coords, d=1.0, b_min=0.45, b_max=0.55, R=R, check_hard_tube=True)
        assert code == 0, f"{sp} failed validity check with code={code}"

        poly, det = verify_tangle_topology(coords, R=R, species=sp)
        assert det == det_exp

        lw = tangle_linking_and_writhe(coords, R=R, species=sp)
        lsums[sp] = lw["L_sum"]

    # Chiral sign and charge ordering checks via open-strand Gauss linking
    assert lsums["electron"] < -1.0
    assert lsums["muon"] < -1.0
    assert lsums["w_boson"] < -1.0
    assert lsums["d_quark"] < -0.4
    assert lsums["u_quark"] > +0.8
    assert abs(lsums["d_quark"]) < abs(lsums["u_quark"]) < abs(lsums["electron"])

    # Tetrahedral quark cap axes must have exact pairwise angle arccos(-1/3) = 109.471 deg
    _, caps_d = init_tangle("d_quark", R=R)
    axes_4 = caps_d.reshape(4, 3)
    for i in range(4):
        for j in range(i + 1, 4):
            assert abs(float(np.dot(axes_4[i], axes_4[j])) - (-1.0 / 3.0)) < 1e-12


def test_phase2_topology_breakers_caught_for_all_new_species():
    R = 10.0
    for sp in ("muon", "d_quark", "u_quark", "w_boson"):
        coords, _ = init_tangle(sp, R=R, d=1.0, slack=1.25)
        # Straighten strands into direct chords between their fixed endpoints (with tiny non-degenerate offsets)
        n_s, N, _ = coords.shape
        t = np.linspace(0.0, 1.0, N)[:, None]
        broken = np.empty_like(coords)
        for s in range(n_s):
            broken[s] = (1.0 - t) * coords[s, 0:1] + t * coords[s, -1:]
            # Distinct non-intersecting 3D bows so straightened chords remain strictly disjoint
            ang = 2.0 * math.pi * s / max(1, n_s) + 0.37
            bow = np.array([math.cos(ang), math.sin(ang), 0.3 * (s - 0.5)])
            broken[s, 1:-1] += (0.8 * np.sin(np.pi * t[1:-1, 0]))[:, None] * bow[None, :]
        with pytest.raises(AssertionError, match="TOPOLOGY VIOLATION"):
            verify_tangle_topology(broken, R=R, species=sp)


def test_tighten_ropelength_invariants_and_geometric_ordering():
    R = 10.0
    tight_res = {}
    for sp in ("electron", "muon", "d_quark", "u_quark", "w_boson"):
        coords, caps = init_tangle(sp, R=R, d=1.0, slack=1.25)
        r = tighten_tangle(
            coords, caps, species=sp, R=R, d=1.0,
            n_sweeps=1800, step_init=0.14, step_final=5e-4, record_interval=60,
        )
        assert r["L_tight"] < r["L_init"] - 3.0
        assert r["min_sep_d"] >= 1.0 - 1e-4
        assert r["min_rcurv_d"] >= 0.5 - 1e-4
        # Endpoints on S^2(R) must remain strictly fixed
        assert np.allclose(r["coords_tight"][:, 0, :], coords[:, 0, :], atol=1e-12)
        assert np.allclose(r["coords_tight"][:, -1, :], coords[:, -1, :], atol=1e-12)
        # Ropelength history must strictly drop overall
        assert r["L_history"][-1] < r["L_init"]
        tight_res[sp] = r

    # Exact geometric theorems:
    # 1. Tetrahedral hooked quarks must exceed the vertex->origin->vertex bound 4R = 40d, with u > d by ~2-3d
    assert tight_res["d_quark"]["L_tight"] > 4.0 * R
    assert tight_res["u_quark"]["L_tight"] > tight_res["d_quark"]["L_tight"] + 1.5
    # 2. Muon's 6-crossing Borromean Higgs braid adds substantial irreducible ropelength over electron
    assert tight_res["muon"]["L_tight"] > tight_res["electron"]["L_tight"] + 8.0
    # 3. Collinear-bundle W-boson tightens to acute crossing angle << cubic electron (~85 deg)
    assert tight_res["w_boson"]["mean_primary_delta_deg"] < 35.0
    assert tight_res["electron"]["mean_primary_delta_deg"] > 75.0


def test_tighten_multistart_reproducibility():
    R = 10.0
    for sp in ("electron", "d_quark"):
        ms = multi_start_tighten(sp, R=R, d=1.0, n_sweeps=1500, record_interval=100)
        assert ms["n_starts"] == 3
        assert ms["L_tight_spread_d"] < 0.25, f"Large multi-start spread for {sp}: {ms['L_tight_spread_d']:.4f}d"


def test_phase2_mcmc_2strand_and_3strand_universality_pipeline():
    R = 10.0
    # Verify tetrahedral rescaled cone factor k = pi / (2 * theta_tet) ~ 1.6439
    theta_tet = SPECIES_INFO["d_quark"]["cone_half_angle_rad"]
    est_tet = evaluate_2026_from_angles(
        np.array([0.1, -0.1, 0.2, -0.2]),
        np.array([0.1, 0.1, -0.1, -0.1]),
        np.array([0.14, 0.14, 0.22, 0.22]),
        theta_cone=theta_tet,
    )
    assert abs(est_tet["theta_cone_deg"] - 54.73561) < 1e-3
    assert abs(est_tet["k_cone"] - (0.5 * math.pi / theta_tet)) < 1e-12
    assert est_tet["inv_alpha0_rescaled_signed"] < est_tet["inv_alpha0_signed"]

    # Smoke-run 2-strand (d_quark) and 3-strand (electron, w_boson) through run_phase2_species_cell
    clasp_dummy = (np.radians([15.0, 45.0, 90.0]), np.array([1.0, 1.0, 1.0]), np.array([1.0, 1.0, 1.0]))
    res_map = {}
    for idx, sp in enumerate(("electron", "d_quark", "w_boson")):
        res = run_phase2_species_cell(
            species=sp, R=R, kappa=2.0, clasp_curve=clasp_dummy,
            n_chains=4, burnin_sweeps=1200, prod_sweeps=2400, sample_interval=100,
            target_rhat=1.20, target_ess=20.0, max_extensions=0,
            base_seed=88001 + 1000 * idx, verbose=False,
        )
        n_s = SPECIES_INFO[sp]["n_strands"]
        assert res["timeseries"]["vartheta"].shape[-1] == 2 * n_s
        assert res["timeseries"]["deltas"].shape[-1] == n_s * (n_s - 1) // 2
        assert res["meta"]["topo_checks_passed"] >= 4
        res_map[sp] = res

    univ = compute_universality_table(res_map, clasp_curve=clasp_dummy, kappa=2.0, ref_shell="5.00")
    assert abs(univ["species"]["electron"]["ratio_to_e_alpha_2022"] - 1.0) < 1e-12
    assert math.isfinite(univ["species"]["d_quark"]["ratio_to_e_alpha_2022"])
    assert math.isfinite(univ["species"]["w_boson"]["ratio_to_e_alpha_2022"])
    assert math.isfinite(univ["species"]["d_quark"]["ratio_sigma2_to_e"])
