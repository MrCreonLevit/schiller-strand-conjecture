"""Tier 1 Verification: Analytical integral & series benchmarks for 2021, 2022, 2026, and 1-loop QED."""

import math
import numpy as np
from scipy import integrate

from strand_sim.analytical import (
    de_vries_fixed_point,
    de_vries_order_approximants,
    eval_2026_gaussian_cone,
    evaluate_triple_integral,
    exact_2021_closed_form,
    exact_2022_closed_form,
    kernel_delta_2021,
    qed_1loop_delta_alpha_inv_asymptotic,
    qed_1loop_delta_alpha_inv_exact,
)


def test_2021_exact_integral_and_kernel():
    sa_cf, inv_cf = exact_2021_closed_form()
    assert abs(sa_cf - 71.0 / (280.0 * math.sqrt(2.0))) < 1e-15
    assert abs(inv_cf - 156800.0 / 5041.0) < 1e-12
    assert abs(inv_cf - 31.10493949613172) < 1e-10

    sa_quad, inv_quad = evaluate_triple_integral(beta_mode="full", pi_mode="none")
    assert abs(sa_quad - sa_cf) < 1e-12
    assert abs(inv_quad - inv_cf) < 1e-10

    # Verify single-crossing delta-kernel (3/8)*sin(delta)*cos^3(delta/2) integrates against sin(delta) to exact value
    sa_kern, _ = integrate.quad(lambda d: kernel_delta_2021(d) * math.sin(d), 0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-13)
    assert abs(sa_kern - sa_cf) < 1e-13


def test_2022_exact_integral_and_sensitivity_variants():
    sa22, inv22 = exact_2022_closed_form(0.5)
    assert abs(inv22 - 124.41975798452688) < 1e-10

    sa22_q, inv22_q = evaluate_triple_integral(beta_mode="full", pi_mode="constant", ratio_pi_pd=0.5)
    assert abs(sa22_q - sa22) < 1e-12
    assert abs(inv22_q - inv22) < 1e-10

    # Sensitivity variants of the 2021-2022 single-crossing spherical integral (see report Table 2)
    _, inv_prose = evaluate_triple_integral(beta_mode="prose", pi_mode="none")
    assert abs(inv_prose - 58.96) < 0.02

    _, inv_21_rad = evaluate_triple_integral(beta_mode="full", radian_norm=True, pi_mode="none")
    assert abs(inv_21_rad - 12.61) < 0.02

    _, inv_22_rad = evaluate_triple_integral(beta_mode="full", radian_norm=True, pi_mode="constant", ratio_pi_pd=0.5)
    assert abs(inv_22_rad - 50.43) < 0.02

    _, inv_unif = evaluate_triple_integral(beta_mode="full", delta_pdf="uniform", pi_mode="none")
    assert abs(inv_unif - 40.45) < 0.02

    _, inv_dbl = evaluate_triple_integral(beta_mode="full", double_sector=True, pi_mode="none")
    assert abs(inv_dbl - 31.104939496 / 4.0) < 1e-6

    _, inv_tan2 = evaluate_triple_integral(beta_mode="full", pi_mode="tan2")
    assert abs(inv_tan2 - 80.99) < 0.02

    _, inv_comp = evaluate_triple_integral(beta_mode="full", pi_mode="complementary")
    assert abs(inv_comp - 59.14) < 0.05


def test_2026_gaussian_cone_and_devries_fixed_point():
    sigma = math.pi / 4.0
    p1_s, p2_s, inv_s = eval_2026_gaussian_cone(sigma, mode="signed")
    assert abs(p1_s - math.exp(-math.pi ** 2 / 8.0)) < 1e-14
    assert abs(inv_s - math.exp(0.5 * math.pi ** 2)) < 1e-11
    assert abs(inv_s - 139.0456372) < 1e-6

    _, _, inv_trunc = eval_2026_gaussian_cone(sigma, mode="truncated")
    assert abs(inv_trunc - 21.50) < 0.02

    _, _, inv_clamp = eval_2026_gaussian_cone(sigma, mode="clamped")
    assert abs(inv_clamp - 21.31) < 0.02

    _, _, inv_abs = eval_2026_gaussian_cone(sigma, mode="abs")
    assert abs(inv_abs - 5.97) < 0.02

    _, _, inv_unif_std = eval_2026_gaussian_cone(sigma / math.sqrt(3.0), mode="signed")
    assert abs(inv_unif_std - 5.18) < 0.02

    # Exact de Vries fixed point to 10^-12
    alpha_dv, inv_dv = de_vries_fixed_point()
    assert abs(inv_dv - 137.0359990958297) < 1e-12
    assert abs(alpha_dv * inv_dv - 1.0) < 1e-15

    approx = de_vries_order_approximants()
    assert abs(approx["inv_alpha_1"] - 137.038339) < 1e-5
    assert abs(approx["inv_alpha_2"] - 137.035999528) < 1e-8


def test_qed_1loop_running_limits():
    # At Q -> 0, exact vacuum polarization vanishes
    d0 = qed_1loop_delta_alpha_inv_exact(np.array([0.0, 1e-5]))
    assert abs(d0[0]) == 0.0 and abs(d0[1]) < 1e-10

    # At high Q/m_e = 1000, exact Uehling matches asymptotic -(2/3pi)*(ln(Q/me) - 5/6) closely
    q_hi = np.array([10.0, 1000.0])
    ex = qed_1loop_delta_alpha_inv_exact(q_hi)
    asy = qed_1loop_delta_alpha_inv_asymptotic(q_hi)
    assert abs(ex[1] - asy[1]) < 1e-4
    # At gamma_L = 1000, shift is ~ -1.29
    assert -1.35 < ex[1] < -1.25
    # At gamma_L = 10, exact shift is ~ -0.32 (small negative screening-removed increase of alpha)
    assert -0.40 < ex[0] < -0.25
