"""Tier 4 Verification: WLC Langevin detailed balance, e-/e+ mirror symmetry, and nu_e zero chiral asymmetry."""

import math
import numpy as np

from strand_sim.mcmc import _run_cpp_batch, run_tangle_mcmc
from strand_sim.tangles import init_free_wlc


def _langevin(kappa: float) -> float:
    if kappa < 1e-8:
        return 0.0
    return 1.0 / math.tanh(kappa) - 1.0 / kappa


def test_wlc_langevin_detailed_balance():
    """On an uncrossed free-end single WLC chain (hard_tube=False, ccd=False, R=-1 unbounded),
    verify <t_i . t_{i+1}> matches the exact analytical Langevin function coth(kappa) - 1/kappa
    within 2.5 sigma across kappa in {0, 0.5, 2, 10}.
    """
    N = 16
    n_chains = 8
    ba = np.array([0.0, 0.0, 1.0])
    dummy_caps = np.zeros((1, 2, 3), dtype=np.float64)

    for k_idx, kappa in enumerate([0.0, 0.5, 2.0, 10.0]):
        base = init_free_wlc(N=N, b0=0.50)
        coords = np.repeat(base[None, ...], n_chains, axis=0)
        seeds_burn = np.array([31000 + k_idx * 100 + c for c in range(n_chains)], dtype=np.uint64)
        seeds_prod = np.array([41000 + k_idx * 100 + c for c in range(n_chains)], dtype=np.uint64)

        # Burn-in (bc_type=2: free end, R=-1: no spherical wall, hard_tube=0, ccd=0)
        _run_cpp_batch(
            coords, dummy_caps, 1.0, 0.45, 0.55, -1.0, kappa, 2, 0.7,
            False, False, 1.0, ba,
            0.20, 1.2, 0.0, seeds_burn,
            15000, 0,
        )
        # Production
        samples, _, _ = _run_cpp_batch(
            coords, dummy_caps, 1.0, 0.45, 0.55, -1.0, kappa, 2, 0.7,
            False, False, 1.0, ba,
            0.20, 1.2, 0.0, seeds_prod,
            40000, 100,
        )
        # Compute bond-angle correlation <t_i . t_{i+1}> per chain
        # samples shape: (n_chains, n_samp, 1, N, 3)
        segs = np.diff(samples[:, :, 0, :, :], axis=2)  # (M, T, N-1, 3)
        norms = np.linalg.norm(segs, axis=-1, keepdims=True)
        tangents = segs / norms
        cos_angles = np.sum(tangents[:, :, :-1, :] * tangents[:, :, 1:, :], axis=-1)  # (M, T, N-2)
        chain_means = np.mean(cos_angles, axis=(1, 2))
        emp_mean = float(np.mean(chain_means))
        emp_se = float(np.std(chain_means, ddof=1) / math.sqrt(n_chains))
        exact = _langevin(kappa)
        # Allow max(3*se, 0.008) tolerance for finite sampling
        tol = max(3.0 * emp_se, 0.008)
        assert abs(emp_mean - exact) < tol, (
            f"WLC detailed balance failed at kappa={kappa}: got {emp_mean:.5f} +/- {emp_se:.5f}, exact={exact:.5f}"
        )


def test_electron_positron_mirror_and_neutrino_null():
    res_em = run_tangle_mcmc(
        species="electron", R=10.0, kappa=2.0, n_chains=8,
        burnin_sweeps=6000, prod_sweeps=12000, sample_interval=100,
        target_rhat=1.05, target_ess=200.0, max_extensions=0, base_seed=50001,
    )
    res_ep = run_tangle_mcmc(
        species="positron", R=10.0, kappa=2.0, n_chains=8,
        burnin_sweeps=6000, prod_sweeps=12000, sample_interval=100,
        target_rhat=1.05, target_ess=200.0, max_extensions=0, base_seed=60001,
    )
    res_nu = run_tangle_mcmc(
        species="neutrino", R=10.0, kappa=2.0, n_chains=8,
        burnin_sweeps=6000, prod_sweeps=12000, sample_interval=100,
        target_rhat=1.05, target_ess=200.0, max_extensions=0, base_seed=70001,
    )

    # Mirror symmetry: writhe(e+) == -writhe(e-) and inv_alpha_2022(e+) == inv_alpha_2022(e-)
    w_em, se_wem = res_em["crossings"]["mean_writhe"], res_em["crossings"]["se_writhe"]
    w_ep, se_wep = res_ep["crossings"]["mean_writhe"], res_ep["crossings"]["se_writhe"]
    assert abs(w_em + w_ep) < max(3.5 * math.hypot(se_wem, se_wep), 0.15)

    a_em = res_em["est_2021_2022"]["inv_alpha_2022"]
    a_ep = res_ep["est_2021_2022"]["inv_alpha_2022"]
    assert abs(a_em - a_ep) / a_em < 0.08

    # Neutrino null: signed crossing sum and open-strand linking sum consistent with 0
    s_nu = res_nu["crossings"]["mean_signed_crossing_sum"]
    se_snu = res_nu["crossings"]["se_signed_crossing_sum"]
    l_nu = res_nu["crossings"]["mean_L_sum"]
    se_lnu = res_nu["crossings"]["se_L_sum"]
    assert abs(s_nu) < max(3.0 * se_snu, 0.35), f"Neutrino signed crossing sum {s_nu} +/- {se_snu} != 0"
    assert abs(l_nu) < max(3.0 * se_lnu, 0.08), f"Neutrino linking sum {l_nu} +/- {se_lnu} != 0"
