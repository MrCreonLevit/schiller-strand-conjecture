"""Tier 5 Verification: Module 2 exact delta = pi/2 symmetry test for both static volume & dynamic trajectory MC."""

import math

from strand_sim.clasp import (
    build_straight_skew_crossing,
    run_dynamic_clasp_grid,
    run_static_clasp_grid,
)


def test_clasp_delta_pi_over_2_symmetry_static_and_dynamic():
    delta = 0.5 * math.pi
    s1, s2 = build_straight_skew_crossing(delta=delta, s_sep=1.25)

    # 1. Method A: Static configuration-space steric clasp volume
    st = run_static_clasp_grid(
        s1, s2, delta=delta, d=1.0, R_gamma=2.5,
        n_beta=32, n_gamma=12, n_samples_per_dir=3000, base_seed=123401,
    )
    r_sec = st["ratio_sector"]
    se_sec = st["se_ratio_sector"]
    assert abs(r_sec - 1.0) < max(3.0 * se_sec, 0.02), (
        f"Static clasp sector ratio at delta=pi/2 failed symmetry: {r_sec:.4f} +/- {se_sec:.4f}"
    )

    # Also verify forward and opposite wedges are equal by symmetry
    assert abs(st["vol_forward_wedge"] - st["vol_opposite_wedge"]) < 0.01

    # 2. Method B: Dynamic twist-transfer trajectories
    dy = run_dynamic_clasp_grid(
        delta=delta, s_sep=1.25, d=1.0, R_gamma=2.5,
        n_beta=16, n_gamma=8, n_trajs_per_dir=48, n_steps=70, base_seed=567801,
    )
    r_dyn_sec = dy["ratio_sector"]
    se_dyn_sec = dy["se_ratio_sector"]
    assert abs(r_dyn_sec - 1.0) < max(3.0 * se_dyn_sec, 0.06), (
        f"Dynamic clasp sector ratio at delta=pi/2 failed symmetry: {r_dyn_sec:.4f} +/- {se_dyn_sec:.4f}"
    )
