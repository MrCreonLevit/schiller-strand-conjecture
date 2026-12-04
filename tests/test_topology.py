"""Tier 3 Verification: Alexander polynomial, braid word, chirality signs, and MCMC topological invariance."""

import numpy as np
import pytest

from strand_sim.geometry import check_config_valid_cpp
from strand_sim.mcmc import _run_cpp_batch
from strand_sim.observables import extract_core_crossings
from strand_sim.tangles import (
    init_amphicheiral_4_1,
    init_electron,
    init_neutrino,
    init_positron,
)
from strand_sim.topology import (
    alexander_polynomial,
    close_octahedral_tangle,
    extract_b3_braid_word,
    projected_crossings_along_n,
    tangle_linking_and_writhe,
    verify_tangle_topology,
)


def test_initial_species_topological_invariants():
    # 1. Electron (e-): Delta(t) = t - 1 + t^-1, |Delta(-1)| = 3, braid word len 3 all positive/consistent, 3 crossings sign -1
    e_coords, _ = init_electron(R=10.0, d=1.0, slack=1.25)
    poly_e, det_e = verify_tangle_topology(e_coords, R=10.0, species="electron")
    assert poly_e == {-1: 1, 0: -1, 1: 1}
    assert det_e == 3

    cr_e = extract_core_crossings(e_coords, d=1.0)
    assert np.all(cr_e["primary_signs"] == -1), f"Expected all -1 signs for e-, got {cr_e['primary_signs']}"

    proj_e = projected_crossings_along_n(e_coords)
    assert len(proj_e) == 3
    assert all(sgn == -1 for (_, _, sgn) in proj_e)

    # Verify exact B_3 braid word on the canonical parametric core initializer (slack=1.0 -> Delta_3 = sigma_2 sigma_1 sigma_2)
    e_canon, _ = init_electron(R=10.0, d=1.0, slack=1.0)
    word_e = extract_b3_braid_word(e_canon)
    assert word_e in ([2, 1, 2], [1, 2, 1], [-2, -1, -2], [-1, -2, -1]), f"Unexpected e- braid word: {word_e}"

    # 2. Positron (e+): reversed crossing signs +1, mirror writhe, same trefoil Alexander polynomial
    p_coords, _ = init_positron(R=10.0, d=1.0, slack=1.25)
    poly_p, det_p = verify_tangle_topology(p_coords, R=10.0, species="positron")
    assert poly_p == {-1: 1, 0: -1, 1: 1} and det_p == 3
    cr_p = extract_core_crossings(p_coords, d=1.0)
    assert np.all(cr_p["primary_signs"] == +1)
    lw_e = tangle_linking_and_writhe(e_coords, R=10.0, species="electron")
    lw_p = tangle_linking_and_writhe(p_coords, R=10.0, species="positron")
    assert abs(lw_e["writhe"] + lw_p["writhe"]) < 1e-6

    # 3. Achiral neutrino (nu_e): Delta(t) = 1, 0 projected crossings along (1,1,1)
    nu_coords, _ = init_neutrino(R=10.0, d=1.0, slack=1.25)
    poly_nu, det_nu = verify_tangle_topology(nu_coords, R=10.0, species="neutrino")
    assert poly_nu == {0: 1} and det_nu == 1
    assert len(projected_crossings_along_n(nu_coords)) == 0

    # 4. Amphicheiral 4-crossing tangle (figure-eight closure 4_1): Delta(t) = -t + 3 - t^-1, |Delta(-1)| = 5
    f8_coords, _ = init_amphicheiral_4_1(R=10.0, d=1.0, slack=1.25)
    poly_f8, det_f8 = verify_tangle_topology(f8_coords, R=10.0, species="amphicheiral_4_1")
    assert poly_f8 == {-1: -1, 0: 3, 1: -1} and det_f8 == 5


def test_topology_invariance_over_1e6_accepted_moves():
    # Run electron tangle across 4 chains until > 10^6 total accepted MCMC moves and verify 100% Delta(t) invariance
    R = 8.0
    base_cfg, cap_axes = init_electron(R=R, d=1.0, slack=1.25)
    n_chains = 4
    coords = np.repeat(base_cfg[None, ...], n_chains, axis=0)
    ba = np.array([0.0, 0.0, 1.0])

    total_accepted = 0
    chunk_idx = 0
    while total_accepted < 1_000_000:
        seeds = np.array([99000 + chunk_idx * 100 + c for c in range(n_chains)], dtype=np.uint64)
        _, _, st = _run_cpp_batch(
            coords, cap_axes, 1.0, 0.45, 0.55, R, 1.0, 0, 0.73,
            True, True, 1.0, ba,
            0.14, 0.45, 0.04, seeds,
            6000, 0,
        )
        total_accepted += int(np.sum(st[:, 1]) + np.sum(st[:, 3]))
        for c in range(n_chains):
            assert check_config_valid_cpp(coords[c], d=1.0, b_min=0.45, b_max=0.55, R=R, check_hard_tube=True) == 0
            verify_tangle_topology(coords[c], R=R, species="electron")
        chunk_idx += 1

    assert total_accepted >= 1_000_000


def test_topology_breaker_is_caught_immediately():
    # Deliberately shift strand 0's core z-offset to pass on the opposite side of strands 1 & 2,
    # mimicking an illicit strand passage that unknots the trefoil closure -> must raise AssertionError!
    e_coords, _ = init_electron(R=10.0, d=1.0, slack=1.0)
    broken = e_coords.copy()
    # Flip z-bump of strand 0 and add small non-degenerate offset so strands stay disjoint in 3D
    # while switching the over/under crossing between strand 0 and strand 2 -> unknot Delta(t) = 1
    broken[0, 1:-1, 2] = -broken[0, 1:-1, 2] + 0.15 * np.sin(np.linspace(0.0, np.pi, broken.shape[1] - 2))
    with pytest.raises(AssertionError, match="TOPOLOGY VIOLATION"):
        verify_tangle_topology(broken, R=10.0, species="electron")
