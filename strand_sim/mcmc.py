"""Module 1 MCMC driver, convergence diagnostics (split-Rhat, Madras-Sokal ESS), and block bootstrap."""

from __future__ import annotations

import ctypes
import math
import time
from typing import Callable, Dict, List, Sequence, Tuple

import numpy as np

from .geometry import check_config_valid_cpp, get_lib
from .observables import (
    delta_vs_sin_metrics,
    evaluate_2021_2022_from_deltas,
    evaluate_2026_from_angles,
    extract_snapshot_timeseries,
)
from .tangles import (
    SPECIES_INFO,
    init_amphicheiral_4_1,
    init_d_quark,
    init_electron,
    init_muon,
    init_neutrino,
    init_positron,
    init_tangle,
    init_u_quark,
    init_w_boson,
)
from .topology import tangle_linking_and_writhe, verify_tangle_topology


def madras_sokal_tau_int(series: np.ndarray, c: float = 5.0) -> float:
    """Integrated autocorrelation time tau_int via Madras-Sokal automatic windowing (c=5).

    Definition: tau_int = 0.5 + sum_{t=1}^{W} rho(t), where W is the smallest lag with W >= c * tau_int(W).
    Returns tau_int >= 0.5 (so ESS = N / (2 * tau_int) <= N).
    """
    x = np.asarray(series, dtype=np.float64)
    n = len(x)
    if n < 8:
        return 0.5
    x = x - np.mean(x)
    var = float(np.dot(x, x)) / n
    if var <= 1e-24:
        return 0.5

    # FFT autocorrelation (zero-padded to >= 2n)
    n_fft = 1 << (2 * n - 1).bit_length()
    fx = np.fft.rfft(x, n=n_fft)
    ac = np.fft.irfft(fx * np.conjugate(fx), n=n_fft)[:n]
    ac /= (var * np.arange(n, 0, -1, dtype=np.float64))

    tau = 0.5
    max_lag = n // 2
    for t in range(1, max_lag):
        if ac[t] <= 0.0 and t >= c * tau:
            break
        tau += float(ac[t])
        if t >= c * tau:
            break
    return max(0.5, tau)


def multi_chain_tau_int_and_ess(chains: np.ndarray) -> Tuple[float, float]:
    """Compute pooled Madras-Sokal tau_int and total ESS across M independent chains of shape (M, N)."""
    arr = np.asarray(chains, dtype=np.float64)
    if arr.ndim == 1:
        arr = arr[None, :]
    M, N = arr.shape
    taus = [madras_sokal_tau_int(arr[m]) for m in range(M)]
    tau_mean = float(np.mean(taus))
    ess = (M * N) / (2.0 * tau_mean)
    return tau_mean, float(ess)


def split_gelman_rubin_rhat(chains: np.ndarray) -> float:
    """Split Gelman-Rubin potential scale reduction factor split-Rhat (Vehtari et al. / BDA3).

    Splits each of the M chains into two equal halves -> 2M chains of length N//2.
    """
    arr = np.asarray(chains, dtype=np.float64)
    M, N = arr.shape
    half = N // 2
    if M < 2 or half < 4:
        return 1.0
    split = np.concatenate([arr[:, :half], arr[:, half : 2 * half]], axis=0)
    m2, n = split.shape
    chain_means = np.mean(split, axis=1)
    chain_vars = np.var(split, axis=1, ddof=1)
    W = float(np.mean(chain_vars))
    if W <= 1e-24:
        return 1.0
    B = float(n * np.var(chain_means, ddof=1))
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return math.sqrt(max(1.0, var_hat / W))


def block_bootstrap_ci(
    data: np.ndarray,
    stat_fn: Callable[[np.ndarray], float],
    block_len: int = 8,
    n_boot: int = 800,
    alpha: float = 0.05,
    seed: int = 12345,
) -> Tuple[float, float, float]:
    """Circular moving-block bootstrap across chain snapshots (first axis = chains, second axis = time).

    Returns (point_estimate, ci_low, ci_high).
    """
    arr = np.asarray(data)
    point = float(stat_fn(arr))
    M, T = arr.shape[:2]
    bl = max(1, min(int(block_len), T // 2 if T >= 2 else 1))
    n_blocks = max(1, int(math.ceil(T / bl)))
    rng = np.random.default_rng(seed)

    boot_vals = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        # Resample chains with replacement and blocks within each chain
        c_idx = rng.integers(0, M, size=M)
        parts = []
        for ci in c_idx:
            starts = rng.integers(0, T, size=n_blocks)
            t_indices = np.concatenate([(s + np.arange(bl)) % T for s in starts])[:T]
            parts.append(arr[ci, t_indices])
        sample = np.stack(parts, axis=0)
        boot_vals[b] = float(stat_fn(sample))

    finite = boot_vals[np.isfinite(boot_vals)]
    if len(finite) < 10:
        return point, float("nan"), float("nan")
    lo = float(np.percentile(finite, 100.0 * (0.5 * alpha)))
    hi = float(np.percentile(finite, 100.0 * (1.0 - 0.5 * alpha)))
    return point, lo, hi


def _run_cpp_batch(
    coords: np.ndarray,
    cap_axes: np.ndarray,
    d: float,
    b_min: float,
    b_max: float,
    R: float,
    kappa: float,
    bc_type: int,
    alpha_cap: float,
    hard_tube: bool,
    ccd: bool,
    oblate_gamma: float,
    boost_axis: np.ndarray,
    delta_loc: float,
    theta_max: float,
    alpha_slide: float,
    seeds: np.ndarray,
    n_sweeps: int,
    sample_interval: int,
) -> Tuple[np.ndarray | None, np.ndarray | None, np.ndarray]:
    """Thin wrapper around cpp_run_mcmc_batch (updates coords in-place)."""
    lib = get_lib()
    n_chains, n_strands, N, _ = coords.shape
    coords_c = np.ascontiguousarray(coords, dtype=np.float64)
    caps_c = np.ascontiguousarray(cap_axes, dtype=np.float64)
    ba_c = np.ascontiguousarray(boost_axis, dtype=np.float64)
    seeds_c = np.ascontiguousarray(seeds, dtype=np.uint64)

    n_samples = (n_sweeps // sample_interval) if sample_interval > 0 else 0
    if n_samples > 0:
        out_samples = np.empty((n_chains, n_samples, n_strands, N, 3), dtype=np.float64)
        out_energies = np.empty((n_chains, n_samples), dtype=np.float64)
        s_ptr = out_samples.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        e_ptr = out_energies.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    else:
        out_samples = None
        out_energies = None
        s_ptr = ctypes.POINTER(ctypes.c_double)()
        e_ptr = ctypes.POINTER(ctypes.c_double)()

    out_stats = np.zeros((n_chains, 6), dtype=np.uint64)

    lib.cpp_run_mcmc_batch(
        coords_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        caps_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_chains, n_strands, N,
        d, b_min, b_max, R, kappa,
        bc_type, alpha_cap, int(hard_tube), int(ccd),
        oblate_gamma, ba_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        delta_loc, theta_max, alpha_slide,
        seeds_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        n_sweeps, sample_interval,
        s_ptr, e_ptr,
        out_stats.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    coords[...] = coords_c
    return out_samples, out_energies, out_stats


def default_shells(R: float, d: float = 1.0) -> List[float]:
    """Concentric measurement shells r_shell in {2.5d, 4d, R/2, 0.8R} (filtered & deduplicated for small R)."""
    raw = [2.5 * d, 4.0 * d, 0.5 * R, 0.8 * R]
    # Keep strictly <= 0.92*R and deduplicate within 0.1*d
    uniq: List[float] = []
    for r in sorted(raw):
        if r <= 0.92 * R and (not uniq or abs(r - uniq[-1]) > 0.15 * d):
            uniq.append(round(r, 4))
    return uniq


def run_tangle_mcmc(
    species: str = "electron",
    R: float = 10.0,
    kappa: float = 2.0,
    d: float = 1.0,
    slack: float = 1.25,
    bc_type: int = 0,
    n_chains: int = 8,
    burnin_sweeps: int = 20000,
    prod_sweeps: int = 60000,
    sample_interval: int = 100,
    topo_check_interval: int = 10000,
    target_rhat: float = 1.02,
    target_ess: float = 1000.0,
    max_extensions: int = 4,
    oblate_gamma: float = 1.0,
    boost_axis: np.ndarray | None = None,
    init_coords: np.ndarray | None = None,
    init_cap_axes: np.ndarray | None = None,
    base_seed: int = 20260101,
    verify_topology: bool = True,
    verbose: bool = False,
) -> Dict[str, object]:
    """Run M parallel topology-preserving MCMC chains with burn-in tuning, periodic Alexander-polynomial
    verification, automatic convergence extension (split-Rhat < target_rhat, ESS >= target_ess),
    and full observable extraction.
    """
    t0 = time.perf_counter()
    b_min, b_max = 0.45 * d, 0.55 * d
    alpha_cap = 0.25 * math.pi - 0.05
    if boost_axis is None:
        boost_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    if init_coords is None:
        base_cfg, cap_axes = init_tangle(species=species, R=R, d=d, slack=slack)
    else:
        base_cfg = np.asarray(init_coords, dtype=np.float64)
        cap_axes = np.asarray(init_cap_axes, dtype=np.float64)

    sp_meta = SPECIES_INFO.get(species, {})
    theta_cone = float(sp_meta.get("cone_half_angle_rad", 0.25 * math.pi))
    alpha_cap = min(alpha_cap, max(0.08, theta_cone - 0.05))

    n_strands, N, _ = base_cfg.shape
    coords = np.repeat(base_cfg[None, ...], n_chains, axis=0)

    # Initial step sizes (tuned during first half of burn-in, strictly frozen afterwards)
    delta_loc = min(0.18 * d, 0.25 * d)
    theta_max = 0.65
    alpha_slide = 0.04

    seed_counter = base_seed
    def next_seeds() -> np.ndarray:
        nonlocal seed_counter
        s = np.array([seed_counter + 10007 * i + 1 for i in range(n_chains)], dtype=np.uint64)
        seed_counter += 1000003
        return s

    # --- Phase 1: Burn-in with step-size adaptation in first half ---
    n_adapt_rounds = 4
    adapt_chunk = max(500, (burnin_sweeps // 2) // n_adapt_rounds)
    for _ in range(n_adapt_rounds):
        _, _, st = _run_cpp_batch(
            coords, cap_axes, d, b_min, b_max, R, kappa, bc_type, alpha_cap,
            True, True, oblate_gamma, boost_axis,
            delta_loc, theta_max, alpha_slide, next_seeds(),
            adapt_chunk, 0,
        )
        acc_loc = float(np.sum(st[:, 1])) / max(1.0, float(np.sum(st[:, 0])))
        acc_crk = float(np.sum(st[:, 3])) / max(1.0, float(np.sum(st[:, 2])))
        if acc_loc < 0.35:
            delta_loc = max(0.03 * d, delta_loc * 0.82)
        elif acc_loc > 0.52:
            delta_loc = min(0.25 * d, delta_loc * 1.18)
        if acc_crk < 0.30:
            theta_max = max(0.08, theta_max * 0.80)
        elif acc_crk > 0.48:
            theta_max = min(1.5, theta_max * 1.20)
        if bc_type == 1:
            acc_sl = float(np.sum(st[:, 5])) / max(1.0, float(np.sum(st[:, 4])))
            if acc_sl < 0.30:
                alpha_slide = max(0.005, alpha_slide * 0.80)
            elif acc_sl > 0.50:
                alpha_slide = min(0.08, alpha_slide * 1.20)

    # Second half of burn-in with strictly frozen step sizes
    rem_burn = max(1000, burnin_sweeps - n_adapt_rounds * adapt_chunk)
    done_burn = 0
    while done_burn < rem_burn:
        step = min(topo_check_interval, rem_burn - done_burn)
        _run_cpp_batch(
            coords, cap_axes, d, b_min, b_max, R, kappa, bc_type, alpha_cap,
            True, True, oblate_gamma, boost_axis,
            delta_loc, theta_max, alpha_slide, next_seeds(),
            step, 0,
        )
        done_burn += step
        if verify_topology:
            for c in range(n_chains):
                code = check_config_valid_cpp(coords[c], d=d, b_min=b_min, b_max=b_max, R=R,
                                              oblate_gamma=oblate_gamma, boost_axis=boost_axis, check_hard_tube=True)
                assert code == 0, f"Validity error code={code} after burn-in on chain {c}"
                verify_tangle_topology(coords[c], R, species)

    # --- Phase 2: Production chunks with periodic topology verification & auto-extension ---
    sample_chunks: List[np.ndarray] = []
    energy_chunks: List[np.ndarray] = []
    total_stats = np.zeros((n_chains, 6), dtype=np.uint64)
    total_prod_sweeps = 0
    topo_checks_passed = 0

    shells = default_shells(R, d=d)
    if bc_type == 1 and (R - shells[-1]) > 0.1 * d:
        shells.append(round(R, 4))
    ref_shell_idx = min(len(shells) - 1, max(0, len(shells) - 2))  # typically R/2

    def run_prod_block(n_sw: int) -> None:
        nonlocal total_prod_sweeps, topo_checks_passed
        # Ensure n_sw is a multiple of sample_interval
        n_sw = max(sample_interval, (n_sw // sample_interval) * sample_interval)
        chunk_sw = max(sample_interval, (topo_check_interval // sample_interval) * sample_interval)
        done = 0
        while done < n_sw:
            step = min(chunk_sw, n_sw - done)
            s_out, e_out, st = _run_cpp_batch(
                coords, cap_axes, d, b_min, b_max, R, kappa, bc_type, alpha_cap,
                True, True, oblate_gamma, boost_axis,
                delta_loc, theta_max, alpha_slide, next_seeds(),
                step, sample_interval,
            )
            sample_chunks.append(s_out)
            energy_chunks.append(e_out)
            total_stats[:] += st
            done += step
            total_prod_sweeps += step
            if verify_topology:
                for c in range(n_chains):
                    code = check_config_valid_cpp(coords[c], d=d, b_min=b_min, b_max=b_max, R=R,
                                                  oblate_gamma=oblate_gamma, boost_axis=boost_axis, check_hard_tube=True)
                    assert code == 0, f"Validity error code={code} in production on chain {c}"
                    verify_tangle_topology(coords[c], R, species)
                topo_checks_passed += n_chains

    run_prod_block(prod_sweeps)

    for ext in range(max_extensions + 1):
        samples_all = np.concatenate(sample_chunks, axis=1)
        energies_all = np.concatenate(energy_chunks, axis=1)
        ts = extract_snapshot_timeseries(samples_all, R=R, d=d, cap_axes=cap_axes, shells=shells)

        # Primary convergence metrics across the M chains
        delta_bar = np.mean(ts["deltas"], axis=2)  # (M, T)
        sigma2_bar = 0.5 * np.mean(ts["polar"][:, :, ref_shell_idx, :] ** 2, axis=2)  # (M, T)

        rhat_delta = split_gelman_rubin_rhat(delta_bar)
        rhat_sigma2 = split_gelman_rubin_rhat(sigma2_bar)
        rhat_E = split_gelman_rubin_rhat(energies_all) if kappa > 0.0 else 1.0

        tau_delta, ess_delta = multi_chain_tau_int_and_ess(delta_bar)
        tau_sigma2, ess_sigma2 = multi_chain_tau_int_and_ess(sigma2_bar)
        tau_E, ess_E = multi_chain_tau_int_and_ess(energies_all) if kappa > 0.0 else (0.5, float(samples_all.shape[0] * samples_all.shape[1]))

        max_rhat = max(rhat_delta, rhat_sigma2, rhat_E)
        min_ess = min(ess_delta, ess_sigma2, ess_E)

        if verbose:
            print(
                f"  [{species} R={R} kappa={kappa} bc={bc_type}] sweeps={total_prod_sweeps} "
                f"Rhat=(d:{rhat_delta:.4f}, s2:{rhat_sigma2:.4f}, E:{rhat_E:.4f}) "
                f"ESS=(d:{ess_delta:.0f}, s2:{ess_sigma2:.0f}, E:{ess_E:.0f})"
            )

        if max_rhat < target_rhat and min_ess >= target_ess:
            break
        if ext < max_extensions:
            # Extend production proportionally to shortfall (capped to stay practical)
            mult = max(1.0, min(2.0, target_ess / max(min_ess, 50.0)))
            extra = int(round(prod_sweeps * 0.75 * mult))
            run_prod_block(extra)

    # Acceptance rates
    acc_loc_rate = float(np.sum(total_stats[:, 1])) / max(1.0, float(np.sum(total_stats[:, 0])))
    acc_crk_rate = float(np.sum(total_stats[:, 3])) / max(1.0, float(np.sum(total_stats[:, 2])))
    acc_sld_rate = float(np.sum(total_stats[:, 5])) / max(1.0, float(np.sum(total_stats[:, 4]))) if bc_type == 1 else 0.0

    # Compute summary observables + block-bootstrap 95% CIs
    bl_len = max(4, int(math.ceil(4.0 * max(tau_delta, tau_sigma2))))
    deltas_flat = ts["deltas"].reshape(-1)
    seps_flat = ts["seps"].reshape(-1)
    signs_sum_per_snap = np.sum(ts["signs"], axis=2)  # (M, T)

    d_metrics = delta_vs_sin_metrics(deltas_flat)
    est_2122 = evaluate_2021_2022_from_deltas(deltas_flat)

    # Block bootstrap CIs for 1/alpha_2021 and 1/alpha_2022
    _, ci21_lo, ci21_hi = block_bootstrap_ci(
        ts["deltas"],
        lambda a: evaluate_2021_2022_from_deltas(a.reshape(-1))["inv_alpha_2021"],
        block_len=bl_len, seed=base_seed + 11,
    )
    _, ci22_lo, ci22_hi = block_bootstrap_ci(
        ts["deltas"],
        lambda a: evaluate_2021_2022_from_deltas(a.reshape(-1))["inv_alpha_2022"],
        block_len=bl_len, seed=base_seed + 13,
    )
    est_2122["inv_alpha_2021_ci95"] = [ci21_lo, ci21_hi]
    est_2122["inv_alpha_2022_ci95"] = [ci22_lo, ci22_hi]

    # Per-shell 2026 observables + CIs
    shell_summaries: Dict[str, Dict[str, object]] = {}
    for si, r_sh in enumerate(shells):
        vt_s = ts["vartheta"][:, :, si, :]
        ph_s = ts["phi"][:, :, si, :]
        pol_s = ts["polar"][:, :, si, :]
        vtu_s = ts["vartheta_unwrap"][:, :, si, :]
        phu_s = ts["phi_unwrap"][:, :, si, :]

        s2026 = evaluate_2026_from_angles(
            vt_s.reshape(-1), ph_s.reshape(-1), pol_s.reshape(-1),
            vtu_s.reshape(-1), phu_s.reshape(-1),
            theta_cone=theta_cone,
        )
        # Bootstrap CI for sigma2_eff and inv_alpha0_signed / trunc / clamp / rescaled
        packed = np.stack([vt_s, ph_s, pol_s], axis=-1)  # (M, T, n_tethers, 3)
        _, s2_lo, s2_hi = block_bootstrap_ci(
            packed,
            lambda a: 0.5 * float(np.mean(a[..., 2] ** 2)),
            block_len=bl_len, seed=base_seed + 20 + si,
        )
        _, isig_lo, isig_hi = block_bootstrap_ci(
            packed,
            lambda a: evaluate_2026_from_angles(a[..., 0].reshape(-1), a[..., 1].reshape(-1), a[..., 2].reshape(-1), theta_cone=theta_cone)["inv_alpha0_signed"],
            block_len=bl_len, seed=base_seed + 30 + si,
        )
        _, itrn_lo, itrn_hi = block_bootstrap_ci(
            packed,
            lambda a: evaluate_2026_from_angles(a[..., 0].reshape(-1), a[..., 1].reshape(-1), a[..., 2].reshape(-1), theta_cone=theta_cone)["inv_alpha0_trunc"],
            block_len=bl_len, seed=base_seed + 40 + si,
        )
        _, iclm_lo, iclm_hi = block_bootstrap_ci(
            packed,
            lambda a: evaluate_2026_from_angles(a[..., 0].reshape(-1), a[..., 1].reshape(-1), a[..., 2].reshape(-1), theta_cone=theta_cone)["inv_alpha0_clamp"],
            block_len=bl_len, seed=base_seed + 50 + si,
        )
        _, ires_lo, ires_hi = block_bootstrap_ci(
            packed,
            lambda a: evaluate_2026_from_angles(a[..., 0].reshape(-1), a[..., 1].reshape(-1), a[..., 2].reshape(-1), theta_cone=theta_cone)["inv_alpha0_rescaled_signed"],
            block_len=bl_len, seed=base_seed + 60 + si,
        )
        s2026["sigma2_eff_ci95"] = [s2_lo, s2_hi]
        s2026["inv_alpha0_signed_ci95"] = [isig_lo, isig_hi]
        s2026["inv_alpha0_trunc_ci95"] = [itrn_lo, itrn_hi]
        s2026["inv_alpha0_clamp_ci95"] = [iclm_lo, iclm_hi]
        s2026["inv_alpha0_rescaled_signed_ci95"] = [ires_lo, ires_hi]
        shell_summaries[f"{r_sh:.2f}"] = s2026

    # Gauss writhe & open-strand linking sampled on a decorrelated subset (64 snapshots across chains)
    n_T = samples_all.shape[1]
    stride_w = max(1, n_T // 8)
    writhes, lsums = [], []
    for c in range(n_chains):
        for t in range(0, n_T, stride_w):
            lw = tangle_linking_and_writhe(samples_all[c, t], R=R, species=species)
            writhes.append(lw["writhe"])
            lsums.append(lw["L_sum"])

    elapsed = time.perf_counter() - t0
    return {
        "meta": {
            "species": species,
            "R": R,
            "d": d,
            "kappa": kappa,
            "slack": slack,
            "N": N,
            "bc_type": bc_type,
            "oblate_gamma": oblate_gamma,
            "n_chains": n_chains,
            "burnin_sweeps": burnin_sweeps,
            "prod_sweeps_per_chain": total_prod_sweeps,
            "sample_interval": sample_interval,
            "n_samples_per_chain": int(samples_all.shape[1]),
            "total_snapshots": int(samples_all.shape[0] * samples_all.shape[1]),
            "topo_checks_passed": topo_checks_passed,
            "elapsed_sec": elapsed,
            "delta_loc": delta_loc,
            "theta_max": theta_max,
            "alpha_slide": alpha_slide,
        },
        "convergence": {
            "acc_local": acc_loc_rate,
            "acc_crankshaft": acc_crk_rate,
            "acc_slide": acc_sld_rate,
            "rhat_delta": rhat_delta,
            "rhat_sigma2": rhat_sigma2,
            "rhat_energy": rhat_E,
            "max_rhat": max(rhat_delta, rhat_sigma2, rhat_E),
            "tau_int_delta_samples": tau_delta,
            "tau_int_sigma2_samples": tau_sigma2,
            "tau_int_energy_samples": tau_E,
            "ess_delta": ess_delta,
            "ess_sigma2": ess_sigma2,
            "ess_energy": ess_E,
            "min_ess": min(ess_delta, ess_sigma2, ess_E),
            "block_len_samples": bl_len,
        },
        "crossings": {
            **d_metrics,
            "mean_sep_d": float(np.mean(seps_flat)),
            "median_sep_d": float(np.median(seps_flat)),
            "std_sep_d": float(np.std(seps_flat, ddof=1)),
            "mean_signed_crossing_sum": float(np.mean(signs_sum_per_snap)),
            "se_signed_crossing_sum": float(np.std(np.mean(signs_sum_per_snap, axis=1), ddof=1) / math.sqrt(n_chains)),
            "mean_secondary_count": float(np.mean(ts["n_secondary"])),
            "mean_writhe": float(np.mean(writhes)),
            "se_writhe": float(np.std(writhes, ddof=1) / math.sqrt(len(writhes))),
            "mean_L_sum": float(np.mean(lsums)),
            "se_L_sum": float(np.std(lsums, ddof=1) / math.sqrt(len(lsums))),
        },
        "est_2021_2022": est_2122,
        "shells": shells,
        "ref_shell_key": f"{shells[ref_shell_idx]:.2f}",
        "est_2026_by_shell": shell_summaries,
        "final_coords": coords,
        "cap_axes": cap_axes,
        "samples": samples_all,
        "timeseries": ts,
    }
