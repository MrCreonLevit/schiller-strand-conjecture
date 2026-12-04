"""Exact analytical evaluators for Schiller's 2021, 2022, and 2026 alpha derivations and 1-loop QED."""

from __future__ import annotations

import math
from typing import Callable, Dict, Tuple

import numpy as np
from scipy import integrate

ALPHA_INV_CODATA_2022 = 137.035999177
ALPHA_INV_PLANCK_SM = 110.0


def pd_schiller(delta: float, beta: float, gamma: float) -> float:
    """Schiller (2021 Eq. 37 / 2022 Eq. 6): p_d(delta, beta, gamma) = cos(theta1)*cos(theta2)."""
    cg = math.cos(gamma)
    c2 = math.cos(0.5 * delta) * math.cos(beta) * cg
    s2 = math.sin(0.5 * delta) * math.sin(beta) * cg
    return c2 * c2 - s2 * s2


def nu_schiller(delta: float, beta: float, gamma: float, radian_norm: bool = False) -> float:
    """Induced phase change nu(delta, beta, gamma). Default is 2021/2022 2*sin(delta)*cos(beta)*cos(gamma)."""
    pref = math.pi if radian_norm else 2.0
    return pref * math.sin(delta) * math.cos(beta) * math.cos(gamma)


def kernel_delta_2021(delta: np.ndarray | float) -> np.ndarray | float:
    """Exact closed-form (beta, gamma)-integrated 2021 kernel: (3/8) * sin(delta) * cos^3(delta/2).

    Integrating kernel_delta_2021(delta) * P(delta) d(delta) over [0, pi/2] gives sqrt(alpha)_2021.
    With P(delta) = sin(delta), this integrates exactly to 71 / (280 * sqrt(2)).
    """
    return (3.0 / 8.0) * np.sin(delta) * (np.cos(0.5 * delta) ** 3)


def kernel_delta_2022(delta: np.ndarray | float, ratio_pi_pd: float = 0.5) -> np.ndarray | float:
    """2022 kernel with p = (1 - ratio_pi_pd) * p_d."""
    return (1.0 - ratio_pi_pd) * kernel_delta_2021(delta)


def exact_2021_closed_form() -> Tuple[float, float]:
    """Exact closed form of Schiller (2021 Eq. 39): sqrt(alpha) = 71/(280*sqrt(2)), 1/alpha = 156800/5041."""
    sqrt_alpha = 71.0 / (280.0 * math.sqrt(2.0))
    inv_alpha = 1.0 / (sqrt_alpha * sqrt_alpha)
    return sqrt_alpha, inv_alpha


def exact_2022_closed_form(ratio_pi_pd: float = 0.5) -> Tuple[float, float]:
    """Exact closed form of Schiller (2022 Eq. 8) with p = (1 - ratio_pi_pd) * p_d."""
    sa21, _ = exact_2021_closed_form()
    sqrt_alpha = (1.0 - ratio_pi_pd) * sa21
    inv_alpha = 1.0 / (sqrt_alpha * sqrt_alpha)
    return sqrt_alpha, inv_alpha


def evaluate_triple_integral(
    beta_mode: str = "full",
    radian_norm: bool = False,
    delta_pdf: str = "sin",
    double_sector: bool = False,
    pi_mode: str = "none",
    ratio_pi_pd: float = 0.5,
    custom_pi_over_pd: Callable[[float, float, float], float] | None = None,
) -> Tuple[float, float]:
    """High-precision quadrature evaluator for Schiller's 2021/2022 triple integral and all audit variants.

    Parameters
    ----------
    beta_mode : {"full", "prose"}
        "full": beta in [-pi/2 + delta/2, +pi/2 - delta/2] (Eq. 39 / Eq. 8).
        "prose": beta in [-delta/2, +delta/2] (2021 p. 61 / 2022 p. 36 text).
    radian_norm : bool
        If False, nu = 2*sin(delta)*cos(beta)*cos(gamma); if True, nu = pi*sin(delta)*cos(beta)*cos(gamma).
    delta_pdf : {"sin", "uniform"}
        P(delta) on [0, pi/2]: sin(delta) or 2/pi.
    double_sector : bool
        If True, integrate both opposite wedges around beta=0 and beta=pi (factor of 2).
    pi_mode : {"none", "constant", "tan2", "complementary", "custom"}
        "none": p = p_d (2021).
        "constant": p = (1 - ratio_pi_pd) * p_d (2022).
        "tan2": p = (1 - tan^2(delta/2)) * p_d.
        "complementary": p = max(0, p_d(delta) - max(0, p_d(pi - delta))).
        "custom": p = (1 - custom_pi_over_pd(delta, beta, gamma)) * p_d.
    """
    # Exact gamma integral of cos^4(gamma) over [-pi/2, pi/2] is 3*pi/8 (when pi_mode does not depend on gamma)
    gamma_integral_cos4 = 3.0 * math.pi / 8.0
    pref_nu = math.pi if radian_norm else 2.0
    sector_mult = 2.0 if double_sector else 1.0

    def p_delta(d: float) -> float:
        return math.sin(d) if delta_pdf == "sin" else (2.0 / math.pi)

    def beta_limit(d: float) -> float:
        return (0.5 * math.pi - 0.5 * d) if beta_mode == "full" else (0.5 * d)

    def delta_integrand(d: float) -> float:
        b_lim = beta_limit(d)
        if b_lim <= 0.0:
            return 0.0

        if pi_mode == "custom" and custom_pi_over_pd is not None:
            def inner_bg(g: float, b: float) -> float:
                pd_val = pd_schiller(d, b, g)
                p_net = pd_val * (1.0 - custom_pi_over_pd(d, b, g))
                return p_net * nu_schiller(d, b, g, radian_norm) * math.cos(g)

            val_bg, _ = integrate.dblquad(
                inner_bg,
                -b_lim, b_lim,
                lambda _: -0.5 * math.pi, lambda _: 0.5 * math.pi,
                epsabs=1e-11, epsrel=1e-10,
            )
            return sector_mult * (3.0 / (8.0 * math.pi)) * p_delta(d) * val_bg

        # Factor out cos^4(gamma) analytically
        c_half = math.cos(0.5 * d)
        s_half = math.sin(0.5 * d)

        def beta_integrand(b: float) -> float:
            cb = math.cos(b)
            sb = math.sin(b)
            pd0 = (c_half * cb) ** 2 - (s_half * sb) ** 2
            if pi_mode == "none":
                p_net = pd0
            elif pi_mode == "constant":
                p_net = (1.0 - ratio_pi_pd) * pd0
            elif pi_mode == "tan2":
                t2 = math.tan(0.5 * d) ** 2
                p_net = (1.0 - t2) * pd0
            elif pi_mode == "complementary":
                # p_d(pi - delta, beta, 0) = (sin(d/2)*cos(b))^2 - (cos(d/2)*sin(b))^2
                pi0 = max(0.0, (s_half * cb) ** 2 - (c_half * sb) ** 2)
                p_net = max(0.0, pd0 - pi0)
            else:
                raise ValueError(f"Unknown pi_mode: {pi_mode}")
            return p_net * cb

        val_b, _ = integrate.quad(beta_integrand, -b_lim, b_lim, epsabs=1e-13, epsrel=1e-12)
        return (
            sector_mult
            * (3.0 / (8.0 * math.pi))
            * gamma_integral_cos4
            * pref_nu
            * math.sin(d)
            * p_delta(d)
            * val_b
        )

    sqrt_alpha, _ = integrate.quad(delta_integrand, 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-12)
    inv_alpha = 1.0 / (sqrt_alpha * sqrt_alpha)
    return sqrt_alpha, inv_alpha


def eval_2026_gaussian_cone(
    sigma: float = math.pi / 4.0,
    mode: str = "signed",
) -> Tuple[float, float, float]:
    """Evaluate Kauffman-Schiller (2026 §29.1) Gaussian cone expectation values.

    Returns (p_1d, p_2d, inv_alpha_0) where p_2d = p_1d^2 and alpha_0 = p_2d^2.

    Modes
    -----
    "signed"    : E[cos(2x)] on (-inf, inf) = exp(-2*sigma^2)  -> alpha_0 = exp(-8*sigma^2).
    "truncated" : E[cos(2x) * 1_{|x| <= pi/4}] on (-inf, inf).
    "clamped"   : E[max(0, cos(2x))] on (-inf, inf).
    "abs"       : E[|cos(2x)|] on (-inf, inf).
    """
    if sigma <= 0.0:
        return 1.0, 1.0, 1.0

    if mode == "signed":
        p_1d = math.exp(-2.0 * sigma * sigma)
    else:
        norm_c = 1.0 / (math.sqrt(2.0 * math.pi) * sigma)

        def pdf(x: float) -> float:
            return norm_c * math.exp(-0.5 * (x / sigma) ** 2)

        if mode == "truncated":
            val, _ = integrate.quad(lambda x: math.cos(2.0 * x) * pdf(x), 0.0, 0.25 * math.pi, epsabs=1e-13, epsrel=1e-12)
            p_1d = 2.0 * val
        elif mode == "clamped":
            # Positive intervals of cos(2x) for x >= 0: [0, pi/4], [3pi/4, 5pi/4], [7pi/4, 9pi/4], ...
            # Integrate over enough positive lobes out to > 12*sigma
            limit = max(12.0 * sigma, 4.0 * math.pi)
            total = 0.0
            v0, _ = integrate.quad(lambda x: math.cos(2.0 * x) * pdf(x), 0.0, 0.25 * math.pi, epsabs=1e-14, epsrel=1e-13)
            total += v0
            k = 1
            while (k - 0.25) * math.pi < limit:
                a = (k - 0.25) * math.pi
                b = (k + 0.25) * math.pi
                vk, _ = integrate.quad(lambda x: math.cos(2.0 * x) * pdf(x), a, b, epsabs=1e-14, epsrel=1e-13)
                total += vk
                k += 1
            p_1d = 2.0 * total
        elif mode == "abs":
            limit = max(12.0 * sigma, 4.0 * math.pi)
            # Integrate piecewise between zeros of cos(2x) at (k + 0.5)*pi/2 for machine precision
            pts = [0.0]
            k = 0
            while (k + 0.5) * 0.5 * math.pi < limit:
                pts.append((k + 0.5) * 0.5 * math.pi)
                k += 1
            pts.append(limit)
            total = 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                vk, _ = integrate.quad(lambda x: abs(math.cos(2.0 * x)) * pdf(x), a, b, epsabs=1e-14, epsrel=1e-13)
                total += vk
            p_1d = 2.0 * total
        else:
            raise ValueError(f"Unknown 2026 cone mode: {mode}")

    p_2d = p_1d * p_1d
    alpha_0 = p_2d * p_2d
    inv_alpha_0 = 1.0 / alpha_0 if alpha_0 > 0.0 else float("inf")
    return p_1d, p_2d, inv_alpha_0


def de_vries_fixed_point(
    alpha_0: float | None = None,
    max_order: int = 30,
    tol: float = 1e-15,
) -> Tuple[float, float]:
    """Solve Hans de Vries / Kauffman-Schiller (2026 Eq. 36) fixed-point equation:

        alpha = alpha_0 * (sum_{n=0}^{max_order} alpha^n / (2*pi)^(n*(n-1)/2))^2.

    Returns (alpha, 1/alpha). Default alpha_0 = exp(-pi^2 / 2).
    Note: for large alpha_0 (> ~0.2), the fixed-point iteration may diverge; returns (nan, nan) if divergent.
    """
    if alpha_0 is None:
        alpha_0 = math.exp(-0.5 * math.pi * math.pi)
    if alpha_0 <= 0.0:
        return 0.0, float("inf")

    two_pi = 2.0 * math.pi
    alpha = alpha_0
    for _ in range(500):
        s = 0.0
        a_pow = 1.0
        for n in range(max_order + 1):
            denom = two_pi ** (0.5 * n * (n - 1))
            term = a_pow / denom
            s += term
            a_pow *= alpha
            if abs(term) < 1e-18 * abs(s):
                break
        alpha_next = alpha_0 * s * s
        if not math.isfinite(alpha_next) or alpha_next > 1.0:
            return float("nan"), float("nan")
        if abs(alpha_next - alpha) <= tol * max(1.0, abs(alpha_next)):
            return alpha_next, 1.0 / alpha_next
        alpha = alpha_next
    return alpha, 1.0 / alpha


def de_vries_order_approximants(alpha_0: float | None = None) -> Dict[str, float]:
    """Return 1/alpha_0, 1/alpha_1 (Eq. 34), 1/alpha_2 (Eq. 35), and full 1/alpha (Eq. 36)."""
    if alpha_0 is None:
        alpha_0 = math.exp(-0.5 * math.pi * math.pi)
    _, inv_a1 = de_vries_fixed_point(alpha_0, max_order=1)
    _, inv_a2 = de_vries_fixed_point(alpha_0, max_order=2)
    _, inv_full = de_vries_fixed_point(alpha_0, max_order=30)
    return {
        "inv_alpha_0": 1.0 / alpha_0,
        "inv_alpha_1": inv_a1,
        "inv_alpha_2": inv_a2,
        "inv_alpha_full": inv_full,
    }


def qed_1loop_delta_alpha_inv_exact(q_over_me: np.ndarray | float) -> np.ndarray:
    """Exact 1-loop QED electron vacuum polarization shift Delta(alpha^{-1})(Q) = alpha^{-1}(Q) - alpha^{-1}(0)
    at spacelike momentum transfer Q = q_over_me * m_e (using Kallen-Sabry / Uehling formula).

    In on-shell renormalization, Pi_ren(Q^2) = (alpha / (3*pi)) * [ -5/3 + 4/x + (1 - 2/x)*sqrt(1+4/x)*ln((sqrt(1+4/x)+1)/(sqrt(1+4/x)-1)) ]
    where x = Q^2 / m_e^2 > 0, and alpha^{-1}(Q) - alpha^{-1}(0) = -(1/alpha) * Pi_ren(Q^2) = -Pi_hat(Q^2).
    """
    q = np.asarray(q_over_me, dtype=np.float64)
    out = np.zeros_like(q)
    small = (q > 0.0) & (q < 1e-2)
    if np.any(small):
        xs = q[small] ** 2
        pi_hat_s = (1.0 / (3.0 * math.pi)) * (xs / 5.0 - (xs ** 2) / 28.0 + (xs ** 3) / 105.0)
        out[small] = -pi_hat_s
    large = q >= 1e-2
    if np.any(large):
        x = q[large] ** 2
        r = np.sqrt(1.0 + 4.0 / x)
        log_term = 2.0 * np.arcsinh(0.5 * q[large])
        pi_hat = (1.0 / (3.0 * math.pi)) * (-5.0 / 3.0 + 4.0 / x + (1.0 - 2.0 / x) * r * log_term)
        out[large] = -pi_hat
    return out


def qed_1loop_delta_alpha_inv_asymptotic(q_over_me: np.ndarray | float) -> np.ndarray:
    """Asymptotic 1-loop QED shift for Q >> m_e: -(2 / (3*pi)) * (ln(Q/m_e) - 5/6)."""
    q = np.asarray(q_over_me, dtype=np.float64)
    return -(2.0 / (3.0 * math.pi)) * (np.log(np.maximum(q, 1e-12)) - 5.0 / 6.0)
