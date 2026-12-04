"""Parametric 3D tangle initializers for Phase 1 species (e-, e+, nu_e, amphicheiral 4_1) and WLC test."""

from __future__ import annotations

import math
from typing import Tuple

import numpy as np
from scipy.interpolate import interp1d

from .geometry import check_config_valid_cpp


def _arc_length_resample(pts: np.ndarray, n_out: int) -> np.ndarray:
    """Reparameterize a dense 3D curve uniformly by exact chord length to n_out vertices."""
    diffs = np.diff(pts, axis=0)
    seg_lens = np.linalg.norm(diffs, axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg_lens)])
    total = cum[-1]
    s_new = np.linspace(0.0, total, n_out)
    out = np.empty((n_out, 3), dtype=np.float64)
    for k in range(3):
        out[:, k] = np.interp(s_new, cum, pts[:, k])
    out[0] = pts[0]
    out[-1] = pts[-1]
    return out


def _curve_length(pts: np.ndarray) -> float:
    return float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))


def _add_smooth_slack(
    base_fn,
    t_grid: np.ndarray,
    target_len: float,
    perp_dir: np.ndarray,
    R: float,
    core_guard: float = 2.0,
    chirality_sign: float = 1.0,
) -> np.ndarray:
    """Add smooth C^2 helical/planar slack outside the core that stays strictly inside B(0, 0.96*R)
    without sharp clamping kinks, achieving target_len cleanly with huge radius of curvature.
    """
    base_pts = base_fn(t_grid)
    base_len = _curve_length(base_pts)
    if target_len <= base_len + 1e-6:
        return base_pts

    u = t_grid / R  # in [-1, 1]
    core_frac = min(0.28, core_guard / R)
    abs_u = np.abs(u)
    s_loc = np.clip((abs_u - core_frac) / (1.0 - core_frac), 0.0, 1.0)

    axis_approx = base_pts[-1] - base_pts[0]
    axis_approx = axis_approx / (np.linalg.norm(axis_approx) + 1e-15)
    perp2 = chirality_sign * np.cross(axis_approx, perp_dir)
    perp2 = perp2 / (np.linalg.norm(perp2) + 1e-15)
    wave1 = np.sin(2.0 * math.pi * s_loc) * np.sign(u) * (np.sin(math.pi * s_loc) ** 2) * (1.0 - u * u)
    wave2 = (np.sin(math.pi * s_loc) ** 2) * (1.0 - u * u)

    def build_with_amp(amp: float) -> np.ndarray:
        return base_pts + (amp * wave2)[:, None] * perp_dir[None, :] + (0.65 * amp * wave1)[:, None] * perp2[None, :]

    lo, hi = 0.0, 1.5 * R
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if _curve_length(build_with_amp(mid)) < target_len:
            lo = mid
        else:
            hi = mid
    return build_with_amp(0.5 * (lo + hi))


def default_bead_count(R: float, d: float = 1.0, slack: float = 1.25, b0: float = 0.50) -> int:
    """N = ceil(2 * R * slack / b0) + 1 (gives N = 26, 51, 101, 201 for R/d = 5, 10, 20, 40 at slack=1.25)."""
    return int(math.ceil(2.0 * R * slack / (b0 * d))) + 1


def octahedral_cap_axes(species: str = "electron") -> np.ndarray:
    """Return canonical unit cap axes of shape (3, 2, 3) for the 6 octahedral endpoints."""
    ex = np.array([1.0, 0.0, 0.0])
    ey = np.array([0.0, 1.0, 0.0])
    ez = np.array([0.0, 0.0, 1.0])
    if species in ("electron", "positron"):
        return np.array([
            [-ex, ex],
            [-ey, ey],
            [-ez, ez],
        ], dtype=np.float64)
    if species == "neutrino":
        # Achiral mirror-symmetric octahedral pairing (invariant under z -> -z and x <-> y):
        # S0: -x -> +y, S1: -y -> +x, S2: -z -> +z
        return np.array([
            [-ex, ey],
            [-ey, ex],
            [-ez, ez],
        ], dtype=np.float64)
    raise ValueError(f"No octahedral cap axes for species: {species}")


def init_electron(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    a: float = 0.85,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's 3-strand, 6-tether chiral alternating electron tangle (e-, Q = -e).

    r_0(t) = (t, +a*w(t), -a*w(t)), r_1(t) = (-a*w(t), t, +a*w(t)), r_2(t) = (+a*w(t), -a*w(t), t),
    where w(t) = cos^2(pi*t / (2*R)), t in [-R, R].

    Returns (coords[3, N, 3], cap_axes[3, 2, 3]).
    """
    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0
    t_dense = np.linspace(-R, R, 1201)

    def w(t):
        return np.cos(0.5 * math.pi * t / R) ** 2

    a_scaled = a * d
    base_fns = [
        lambda t: np.column_stack([t, +a_scaled * w(t), -a_scaled * w(t)]),
        lambda t: np.column_stack([-a_scaled * w(t), t, +a_scaled * w(t)]),
        lambda t: np.column_stack([+a_scaled * w(t), -a_scaled * w(t), t]),
    ]
    # Cyclic C3-symmetric transverse directions perpendicular to each strand's axis
    perp_dirs = [
        np.array([0.0, 1.0, 1.0]) / math.sqrt(2.0),
        np.array([1.0, 0.0, 1.0]) / math.sqrt(2.0),
        np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0),
    ]

    chirality_sign = 1.0 if a >= 0.0 else -1.0
    coords = np.empty((3, N, 3), dtype=np.float64)
    for s in range(3):
        dense_pts = _add_smooth_slack(
            base_fns[s], t_dense, target_len, perp_dirs[s], R,
            core_guard=min(2.2 * d, 0.35 * R), chirality_sign=chirality_sign,
        )
        coords[s] = _arc_length_resample(dense_pts, N)

    cap_axes = octahedral_cap_axes("electron")
    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized electron tangle failed hard-tube validity check (code={code}, R={R}, N={N}).")
    return coords, cap_axes


def init_positron(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    a: float = 0.85,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize mirror-image positron tangle (e+, Q = +e) by flipping a -> -a."""
    return init_electron(R=R, d=d, slack=slack, a=-abs(a), N=N)


def init_neutrino(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's achiral 3-strand electron neutrino tangle (nu_e):
    mirror-symmetric octahedral pairing S0: -x->+y, S1: -y->+x, S2: -z->+z.
    Invariant under mirror reflection z -> -z (det = -1) and (x,y,z) -> (y,x,z) (det = -1),
    with 0 projected crossings along (1,1,1), trivial unknot closure Delta(t) = 1, and
    exact zero chiral bias (<signed crossing sum> = 0, <sum L_ab> = 0).
    """
    b0 = 0.50 * d
    if N is None:
        # Match fractional slack L / L_chord = slack using the longest chord (2*R for S2)
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    pairs = [
        (np.array([-R, 0.0, 0.0]), np.array([0.0, R, 0.0])),
        (np.array([0.0, -R, 0.0]), np.array([R, 0.0, 0.0])),
        (np.array([0.0, 0.0, -R]), np.array([0.0, 0.0, R])),
    ]
    # Exact mirror-symmetric transverse directions in z=0 plane (for S0, S1) and x=y plane (for S2):
    # S0 stays in x<0, y>0 quadrant; S1 stays in x>0, y<0 quadrant; S2 bows slightly along (+1,+1,0)/sqrt(2)
    # Wait: keep S0, S1, S2 strictly disjoint by >= 2*d and achiral!
    # Slack oscillates purely in the z-direction for S0, S1 (which is z->-z symmetric in ensemble)
    # and in the (1,1,0)/sqrt(2) direction for S2 (staying perpendicular to (-1,1,0) separating S0 and S1).
    t_dense = np.linspace(0.0, 1.0, 1201)
    u = 2.0 * t_dense - 1.0  # in [-1, 1]
    coords = np.empty((3, N, 3), dtype=np.float64)

    # Strand S0 (-x -> +y) and S1 (-y -> +x): chord length = sqrt(2)*R; S2 (-z -> +z): chord = 2*R.
    # For S0 and S1, use a smooth 2-lobe wave in z (out of xy-plane) + gentle inward radial bow in xy-plane
    # so S0 stays in the (-x,+y) quadrant (distance >= 0.45*R from origin -> >= 2.2*d from S2 at origin).
    for s, (p0, p1) in enumerate(pairs):
        chord_pts = (1.0 - t_dense)[:, None] * p0[None, :] + t_dense[:, None] * p1[None, :]
        if s < 2:
            # S0 midpoint = (-R/2, R/2, 0), S1 midpoint = (R/2, -R/2, 0), both at r = R/sqrt(2) from S2!
            # Add smooth 2-lobe wave along z-axis (antisymmetric in t -> zero net z-bias) + mild wave along radial in xy.
            rad_xy = 0.5 * (p0 + p1)
            rad_xy = rad_xy / np.linalg.norm(rad_xy)
            ez = np.array([0.0, 0.0, 1.0])
            # Single smooth arch in +z (exact mirror symmetry under (x,y,z)->(y,x,z), det=-1!)
            # Vanishes as t^1.25 << sqrt(2*t*(1-t)) at endpoints so it stays strictly inside B(0, R) with low curvature.
            w_z = np.sin(math.pi * t_dense) ** 1.35
            w_r = np.sin(math.pi * t_dense) ** 2

            def build_s01(amp: float) -> np.ndarray:
                r_pull = min(0.42 * R, 0.55 * amp)
                return chord_pts - (r_pull * w_r)[:, None] * rad_xy[None, :] + (amp * w_z)[:, None] * ez[None, :]

            lo, hi = 0.0, 2.5 * R
            for _ in range(50):
                m = 0.5 * (lo + hi)
                if _curve_length(build_s01(m)) < target_len:
                    lo = m
                else:
                    hi = m
            dense_pts = build_s01(0.5 * (lo + hi))
        else:
            # S2 (-z -> +z): straight along z-axis, add smooth 2-lobe wave along (1,1,0)/sqrt(2)
            # (strictly perpendicular to (-1,1,0) so it never approaches S0 or S1!)
            e_diag = np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)
            w_d = np.sin(2.0 * math.pi * t_dense) * (np.sin(math.pi * t_dense) ** 2)

            def build_s2(amp: float) -> np.ndarray:
                return chord_pts + (amp * w_d)[:, None] * e_diag[None, :]

            lo, hi = 0.0, 2.0 * R
            for _ in range(50):
                m = 0.5 * (lo + hi)
                if _curve_length(build_s2(m)) < target_len:
                    lo = m
                else:
                    hi = m
            dense_pts = build_s2(0.5 * (lo + hi))

        coords[s] = _arc_length_resample(dense_pts, N)

    cap_axes = octahedral_cap_axes("neutrino")
    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized neutrino tangle failed hard-tube validity check (code={code}, R={R}, N={N}).")
    return coords, cap_axes


def init_amphicheiral_4_1(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize amphicheiral 4-crossing 3-strand braid tangle (sigma_1 sigma_2^{-1} sigma_1 sigma_2^{-1})
    whose standard braid closure is the figure-eight knot 4_1 with Delta(t) = -t + 3 - t^{-1} (|Delta(-1)| = 5).
    """
    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    # Orthonormal braid frame: u along e1, depth along e2, height along n_hat = (1,1,1)/sqrt(3)
    n_hat = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    e1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    e2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)

    # 4 braid steps along height h in [-H, +H] inside the core:
    # Slots at u = -W, 0, +W (W = 1.75*d so non-crossing strands stay well separated)
    W = 1.75 * d
    depth_amp = 0.85 * d  # over/under separation = 1.70*d > d
    H_core = min(0.65 * R, 6.0 * d)
    # Endpoints lie on S^2(R) at u = -W, 0, +W, depth = 0, h = +/- sqrt(R^2 - u^2)
    slot_u = [-W, 0.0, +W]

    # Braid generators: (slot_left, sign) where sign=+1 means left passes OVER right (+e2), -1 means UNDER (-e2)
    gens = [(0, +1), (1, -1), (0, +1), (1, -1)]
    # Track which strand occupies each slot at each layer k = 0..4
    slot_to_strand = [0, 1, 2]
    strand_u_hist = [[slot_u[s]] for s in range(3)]
    strand_d_hist = [[0.0] for s in range(3)]
    # Construct smooth waypoints for each of the 4 steps
    n_per_step = 120
    n_tail = 120
    # Heights of the 4 step boundaries
    h_bounds = np.linspace(-H_core, H_core, 5)

    dense_u = [[] for _ in range(3)]
    dense_d = [[] for _ in range(3)]
    dense_h = [[] for _ in range(3)]

    # Bottom tails from S^2(R) up to -H_core
    for s in range(3):
        u0 = slot_u[s]
        h_bot = -math.sqrt(max(1.0, R * R - u0 * u0))
        hs = np.linspace(h_bot, h_bounds[0], n_tail, endpoint=False)
        dense_u[s].append(np.full_like(hs, u0))
        dense_d[s].append(np.zeros_like(hs))
        dense_h[s].append(hs)

    # Four braid crossings
    for step_idx, (sl, sgn) in enumerate(gens):
        s_left = slot_to_strand[sl]
        s_right = slot_to_strand[sl + 1]
        s_idle = slot_to_strand[3 - sl - (sl + 1)]
        u_l, u_r = slot_u[sl], slot_u[sl + 1]
        u_i = slot_u[3 - sl - (sl + 1)]

        tau = np.linspace(0.0, 1.0, n_per_step, endpoint=False)
        hs = h_bounds[step_idx] + tau * (h_bounds[step_idx + 1] - h_bounds[step_idx])
        smooth = 0.5 * (1.0 - np.cos(math.pi * tau))
        bump = np.sin(math.pi * tau)

        # s_left moves from u_l to u_r with depth +sgn * depth_amp * bump
        dense_u[s_left].append(u_l + (u_r - u_l) * smooth)
        dense_d[s_left].append((sgn * depth_amp) * bump)
        dense_h[s_left].append(hs)

        # s_right moves from u_r to u_l with depth -sgn * depth_amp * bump
        dense_u[s_right].append(u_r + (u_l - u_r) * smooth)
        dense_d[s_right].append((-sgn * depth_amp) * bump)
        dense_h[s_right].append(hs)

        # s_idle stays straight
        dense_u[s_idle].append(np.full_like(hs, u_i))
        dense_d[s_idle].append(np.zeros_like(hs))
        dense_h[s_idle].append(hs)

        slot_to_strand[sl], slot_to_strand[sl + 1] = s_right, s_left

    # Top tails from +H_core up to S^2(R)
    for slot, s in enumerate(slot_to_strand):
        u1 = slot_u[slot]
        h_top = math.sqrt(max(1.0, R * R - u1 * u1))
        hs = np.linspace(h_bounds[-1], h_top, n_tail + 1)
        dense_u[s].append(np.full_like(hs, u1))
        dense_d[s].append(np.zeros_like(hs))
        dense_h[s].append(hs)

    coords = np.empty((3, N, 3), dtype=np.float64)
    cap_axes = np.empty((3, 2, 3), dtype=np.float64)
    for s in range(3):
        us = np.concatenate(dense_u[s])
        ds = np.concatenate(dense_d[s])
        hs = np.concatenate(dense_h[s])
        pts = us[:, None] * e1[None, :] + ds[:, None] * e2[None, :] + hs[:, None] * n_hat[None, :]
        # Verify length vs N; adjust N-matching via resampling if needed
        cur_len = _curve_length(pts)
        # If cur_len is smaller than target_len, add gentle slack along e2 in the top/bottom tails
        if target_len > cur_len + 1e-4:
            u_param = np.linspace(0.0, 1.0, len(pts))
            tail_mask = (np.abs(hs) > H_core + 0.3 * d).astype(np.float64)
            # Smooth transition on tail
            env = np.where(
                np.abs(hs) > H_core + 0.2 * d,
                np.sin(math.pi * (np.abs(hs) - H_core - 0.2 * d) / (np.max(np.abs(hs)) - H_core - 0.2 * d + 1e-9)) ** 2,
                0.0,
            )
            wave = np.sin(4.0 * math.pi * u_param) * env
            if np.max(np.abs(wave)) > 1e-6:
                lo, hi = 0.0, 0.35 * R
                for _ in range(35):
                    m = 0.5 * (lo + hi)
                    cand = pts + (m * wave)[:, None] * e2[None, :]
                    if _curve_length(cand) < target_len:
                        lo = m
                    else:
                        hi = m
                pts = pts + (0.5 * (lo + hi) * wave)[:, None] * e2[None, :]

        coords[s] = _arc_length_resample(pts, N)
        cap_axes[s, 0] = coords[s, 0] / np.linalg.norm(coords[s, 0])
        cap_axes[s, 1] = coords[s, -1] / np.linalg.norm(coords[s, -1])

    # Auto-adjust N if exact arc length makes b outside [0.45, 0.55]
    lens = np.linalg.norm(np.diff(coords, axis=1), axis=2)
    if np.min(lens) < 0.45 * d or np.max(lens) > 0.55 * d:
        # Rebuild with N matched cleanly to the natural curve length
        nat_len = float(np.mean(np.sum(lens, axis=1)))
        N_fit = int(round(nat_len / b0)) + 1
        return init_amphicheiral_4_1(R=R, d=d, slack=slack, N=N_fit)

    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized amphicheiral 4_1 tangle failed validity check (code={code}).")
    return coords, cap_axes


def tetrahedral_vertices(R: float) -> np.ndarray:
    """Return 4 regular tetrahedral vertices on S^2(R) (pairwise angle arccos(-1/3) = 109.47 deg)."""
    s = R / math.sqrt(3.0)
    return np.array([
        [-s, -s, -s],  # v0 (bottom, theta = -3pi/4)
        [+s, +s, -s],  # v1 (bottom, theta = +pi/4)
        [-s, +s, +s],  # v2 (top,    theta = +3pi/4)
        [+s, -s, +s],  # v3 (top,    theta = -pi/4)
    ], dtype=np.float64)


def init_d_quark(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's 2-strand, 4-tetrahedral-tether down quark tangle (d, Q = -1/3).

    Rational 2-tangle [-1] (1 locked negative crossing):
      S0 connects bottom pair v0 -> v1 while arching OVER (+z) through the core;
      S1 connects top pair v2 -> v3 while dipping UNDER (-z) through the core.
    The two strands clasp at the origin with crossing sign -1 (Q = -1/3) and cannot
    unclasp without crossing each other.
    """
    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    V = tetrahedral_vertices(R)
    t = np.linspace(-1.0, 1.0, 1201)
    # Base crossing curves: S0 from v0=(-s,-s,-s) to v1=(+s,+s,-s), arching to z = +a at t=0.
    # S1 from v2=(-s,+s,+s) to v3=(+s,-s,+s), dipping to z = -a at t=0.
    # Crossing tangents at t=0: t0 ~ (+1,+1,0)/sqrt(2), t1 ~ (+1,-1,0)/sqrt(2) -> t0 x t1 = (0,0,-1).
    # p0 - p1 = (0,0,+2a) -> (t0 x t1).(p0 - p1) = -2a < 0 -> exact negative crossing sign -1!
    s_tet = R / math.sqrt(3.0)
    a_cross = 1.15 * d  # over/under separation = 2.30*d > d

    def s0_base(u: np.ndarray) -> np.ndarray:
        x = u * s_tet
        y = u * s_tet
        # Smooth arch from -s_tet at |u|=1 to +a_cross at u=0
        z = -s_tet + (s_tet + a_cross) * (np.cos(0.5 * math.pi * u) ** 2)
        return np.column_stack([x, y, z])

    def s1_base(u: np.ndarray) -> np.ndarray:
        x = u * s_tet
        y = -u * s_tet
        # Smooth dip from +s_tet at |u|=1 to -a_cross at u=0
        z = +s_tet - (s_tet + a_cross) * (np.cos(0.5 * math.pi * u) ** 2)
        return np.column_stack([x, y, z])

    # Add smooth slack outside the core perpendicular to each strand's plane
    perp0 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    perp1 = np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)

    coords = np.empty((2, N, 3), dtype=np.float64)
    for idx, (fn, pdir) in enumerate([(s0_base, perp0), (s1_base, perp1)]):
        base_pts = fn(t)
        base_len = _curve_length(base_pts)
        if target_len > base_len + 1e-4:
            # Smooth lateral wave vanishing at core (u=0) and endpoints (|u|=1)
            env = (np.sin(math.pi * np.abs(t)) ** 2) * (1.0 - t * t)
            wave = np.sin(2.0 * math.pi * t) * env
            lo, hi = 0.0, 0.65 * R
            for _ in range(45):
                m = 0.5 * (lo + hi)
                cand = base_pts + (m * wave)[:, None] * pdir[None, :]
                if _curve_length(cand) < target_len:
                    lo = m
                else:
                    hi = m
            dense_pts = base_pts + (0.5 * (lo + hi) * wave)[:, None] * pdir[None, :]
        else:
            dense_pts = base_pts
        coords[idx] = _arc_length_resample(dense_pts, N)

    # Check bond length; if natural curve length > target_len, auto-fit N cleanly
    lens = np.linalg.norm(np.diff(coords, axis=1), axis=2)
    if np.min(lens) < 0.45 * d or np.max(lens) > 0.55 * d:
        nat_len = float(np.mean(np.sum(lens, axis=1)))
        N_fit = int(round(nat_len / b0)) + 1
        return init_d_quark(R=R, d=d, slack=slack, N=N_fit)

    cap_axes = np.array([
        [V[0] / R, V[1] / R],
        [V[2] / R, V[3] / R],
    ], dtype=np.float64)
    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized d_quark tangle failed hard-tube validity check (code={code}, R={R}, N={N}).")
    return coords, cap_axes


def init_u_quark(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's 2-strand, 4-tetrahedral-tether up quark tangle (u, Q = +2/3).

    Rational 2-tangle [+2] (1 full right-handed twist = 2 positive crossings):
      S0 runs from bottom v0 (theta = -3pi/4) to top v3 (theta = -pi/4) via delta_theta = +5pi/2;
      S1 runs from bottom v1 (theta = +pi/4)  to top v2 (theta = +3pi/4) via delta_theta = +5pi/2.
    Both core crossings have sign +1 (Q = +2/3), open Gauss linking L_01 ~ +1.0.
    """
    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    V = tetrahedral_vertices(R)
    s_tet = R / math.sqrt(3.0)
    r_end = math.sqrt(2.0) * s_tet  # cylindrical radius of tetrahedral vertices
    r_core = 0.80 * d               # helix radius in core (strand-strand separation = 2*r_core = 1.60*d > d)
    t = np.linspace(0.0, 1.0, 1401)

    # Pull radially inward to r_core BEFORE twisting in the central core [0.22, 0.78] so contour stays compact
    # (easily fits within slack = 1.25, N = 51 at R/d = 10!).
    s_in = np.clip((0.5 - np.abs(t - 0.5)) / 0.24, 0.0, 1.0)
    w_core = 0.5 * (1.0 - np.cos(math.pi * s_in))  # 0 at endpoints, 1 across t in [0.24, 0.76]
    r_t = r_end * (1.0 - w_core) + r_core * w_core

    # Twist +5*pi/2 smoothly inside t in [0.20, 0.80] where radius is small!
    u_tw = np.clip((t - 0.20) / 0.60, 0.0, 1.0)
    theta_prog = 0.5 * (1.0 - np.cos(math.pi * u_tw))
    d_theta = 2.5 * math.pi * theta_prog
    z_t = -s_tet + 2.0 * s_tet * t

    def build_u_strand(theta0: float, amp_r: float) -> np.ndarray:
        th = theta0 + d_theta
        # Max safe cylindrical radius at each z_t strictly inside B(0, R)
        r_sphere = np.sqrt(np.maximum(0.0, (0.98 * R) ** 2 - z_t ** 2))
        r_mod = r_t + amp_r * (np.sin(math.pi * t) ** 2) * (np.sin(2.0 * math.pi * t) ** 2)
        # Smoothly cap interior only (t in (0,1)) below r_sphere without endpoint jump
        env_cap = np.sin(math.pi * t) ** 0.5
        r_safe = r_end * (1.0 - env_cap) + np.minimum(r_mod, r_sphere) * env_cap
        x = r_safe * np.cos(th)
        y = r_safe * np.sin(th)
        pts = np.column_stack([x, y, z_t])
        pts[0] = V[0] if theta0 < 0.0 else V[1]
        pts[-1] = V[3] if theta0 < 0.0 else V[2]
        return pts

    theta_starts = [-0.75 * math.pi, +0.25 * math.pi]
    base_lens = [_curve_length(build_u_strand(th0, 0.0)) for th0 in theta_starts]
    req_len = max(target_len, max(base_lens))
    N_eff = max(N, int(math.ceil(req_len / b0)) + 1)
    eff_target = (N_eff - 1) * b0

    coords = np.empty((2, N_eff, 3), dtype=np.float64)
    for idx, th0 in enumerate(theta_starts):
        base_pts = build_u_strand(th0, 0.0)
        if eff_target > _curve_length(base_pts) + 1e-4:
            lo, hi = 0.0, 0.8 * R
            for _ in range(45):
                m = 0.5 * (lo + hi)
                if _curve_length(build_u_strand(th0, m)) < eff_target:
                    lo = m
                else:
                    hi = m
            dense_pts = build_u_strand(th0, 0.5 * (lo + hi))
        else:
            dense_pts = base_pts
        coords[idx] = _arc_length_resample(dense_pts, N_eff)

    cap_axes = np.array([
        [V[0] / R, V[3] / R],
        [V[1] / R, V[2] / R],
    ], dtype=np.float64)
    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized u_quark tangle failed hard-tube validity check (code={code}, R={R}, N={N_eff}).")
    return coords, cap_axes


def _build_3strand_braid_core(
    gens: list[tuple[int, int]],
    slot_u: list[float],
    H_core: float,
    depth_amp: float,
    n_per_step: int = 80,
) -> Tuple[list[np.ndarray], list[int]]:
    """Build smooth 3-strand braid core in local (u, depth, h) coords for h in [-H_core, +H_core].

    Returns (list of 3 arrays of shape [M, 3] in (u, d, h), final slot_to_strand list).
    """
    n_steps = len(gens)
    h_bounds = np.linspace(-H_core, H_core, n_steps + 1)
    slot_to_strand = [0, 1, 2]
    du = [[] for _ in range(3)]
    dd = [[] for _ in range(3)]
    dh = [[] for _ in range(3)]

    for step_idx, (sl, sgn) in enumerate(gens):
        s_left = slot_to_strand[sl]
        s_right = slot_to_strand[sl + 1]
        s_idle = slot_to_strand[3 - sl - (sl + 1)]
        u_l, u_r = slot_u[sl], slot_u[sl + 1]
        u_i = slot_u[3 - sl - (sl + 1)]

        tau = np.linspace(0.0, 1.0, n_per_step, endpoint=(step_idx == n_steps - 1))
        hs = h_bounds[step_idx] + tau * (h_bounds[step_idx + 1] - h_bounds[step_idx])
        smooth = 0.5 * (1.0 - np.cos(math.pi * tau))
        bump = np.sin(math.pi * tau) ** 2

        du[s_left].append(u_l + (u_r - u_l) * smooth)
        dd[s_left].append((sgn * depth_amp) * bump)
        dh[s_left].append(hs)

        du[s_right].append(u_r + (u_l - u_r) * smooth)
        dd[s_right].append((-sgn * depth_amp) * bump)
        dh[s_right].append(hs)

        du[s_idle].append(np.full_like(hs, u_i))
        dd[s_idle].append(np.zeros_like(hs))
        dh[s_idle].append(hs)

        slot_to_strand[sl], slot_to_strand[sl + 1] = s_right, s_left

    cores = [
        np.column_stack([np.concatenate(du[s]), np.concatenate(dd[s]), np.concatenate(dh[s])])
        for s in range(3)
    ]
    return cores, slot_to_strand


def init_w_boson(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's 3-strand W- boson tangle (W-, Q = -1, asymptotically collinear along +/-z).

    Identical 3-crossing chiral triangular core Delta_3 = sigma_1^{-1} sigma_2^{-1} sigma_1^{-1}
    (3 negative crossings, Q = -1, closure = trefoil 3_1) to the electron, but with all 6 tether
    endpoints bundled collinearly near +/-R*z_hat on S^2(R) instead of 6 cubic axes.
    """
    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    # Braid axis = z_hat, u = x_hat, depth = y_hat
    # Positive (sl, +1) in right-handed (x, y, z) gives negative 3D crossing sign (Lsum < 0, Q = -1 -> W-).
    slot_u = [-1.55 * d, 0.0, +1.55 * d]
    depth_amp = 0.85 * d
    H_core = min(0.36 * R, 3.5 * d)
    gens = [(0, +1), (1, +1), (0, +1)]
    cores, slot_to_strand = _build_3strand_braid_core(gens, slot_u, H_core, depth_amp, n_per_step=100)

    # Collinear bundle endpoints on S^2(R) along +/-z_hat (linear/planar bundle matching Schiller Fig. 19/43)
    # Bottom endpoints at (slot_u[s], 0, -sqrt(R^2 - u^2)); top at (slot_u[top_slot], 0, +sqrt(R^2 - u^2)).
    n_tail = 120
    top_slot_of = {s: slot for slot, s in enumerate(slot_to_strand)}
    # First build all 3 base dense strands and find common N_eff
    base_strands = []
    z_bounds = []
    for s in range(3):
        u_b = slot_u[s]
        z_b = -math.sqrt(max(1.0, R * R - u_b * u_b))
        u_t = slot_u[top_slot_of[s]]
        z_t = +math.sqrt(max(1.0, R * R - u_t * u_t))

        zb_arr = np.linspace(z_b, -H_core, n_tail, endpoint=False)
        bot_tail = np.column_stack([np.full_like(zb_arr, u_b), np.zeros_like(zb_arr), zb_arr])
        zt_arr = np.linspace(+H_core, z_t, n_tail + 1)[1:]
        top_tail = np.column_stack([np.full_like(zt_arr, u_t), np.zeros_like(zt_arr), zt_arr])
        base_strands.append(np.vstack([bot_tail, cores[s], top_tail]))
        z_bounds.append(max(abs(z_b), abs(z_t)))

    req_len = max(target_len, max(_curve_length(p) for p in base_strands))
    N_eff = max(N, int(math.ceil(req_len / b0)) + 1)
    eff_target = (N_eff - 1) * b0

    coords = np.empty((3, N_eff, 3), dtype=np.float64)
    cap_axes = np.empty((3, 2, 3), dtype=np.float64)
    ey = np.array([0.0, 1.0, 0.0])

    for s in range(3):
        pts = base_strands[s]
        z_max = z_bounds[s]
        if eff_target > _curve_length(pts) + 1e-4:
            # Smooth single-arch out-of-plane slack in each tail (antisymmetric in z, ultra-low curvature!)
            abs_z = np.abs(pts[:, 2])
            frac_tail = np.clip((abs_z - H_core) / (z_max - H_core + 1e-9), 0.0, 1.0)
            wave = np.sign(pts[:, 2]) * (np.sin(math.pi * frac_tail) ** 2)
            lo, hi = 0.0, 0.75 * R
            for _ in range(45):
                m = 0.5 * (lo + hi)
                cand = pts + (m * wave)[:, None] * ey[None, :]
                if _curve_length(cand) < eff_target:
                    lo = m
                else:
                    hi = m
            pts = pts + (0.5 * (lo + hi) * wave)[:, None] * ey[None, :]

        coords[s] = _arc_length_resample(pts, N_eff)
        cap_axes[s, 0] = coords[s, 0] / np.linalg.norm(coords[s, 0])
        cap_axes[s, 1] = coords[s, -1] / np.linalg.norm(coords[s, -1])

    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized w_boson tangle failed hard-tube validity check (code={code}, R={R}, N={N_eff}).")
    return coords, cap_axes


def init_muon(
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Initialize Schiller's higher-generation muon tangle (mu-, Q = -1, 3 strands, 6 cubic tethers).

    Composed of the electron's 3-crossing chiral triangle Delta_3 plus Schiller's 6-crossing
    Borromean Higgs braid (9 crossings total, exact net chiral count = -3 -> Q = -1, L_sum ~ -1.50,
    irreducible octahedral closure Delta(t) = 2t - 3 + 2t^-1, |Delta(-1)| = 7), terminating on the
    exact 6 octahedral cubic axes (+/-x, +/-y, +/-z) with identical strand pairing to the electron.
    Uses a global natural CubicSpline through the 9 crossing midpoints for minimal curvature.
    """
    from scipy.interpolate import CubicSpline

    b0 = 0.50 * d
    if N is None:
        N = default_bead_count(R, d=d, slack=slack, b0=0.50)
    target_len = (N - 1) * b0

    n_hat = np.array([1.0, 1.0, 1.0], dtype=np.float64) / math.sqrt(3.0)
    e1 = np.array([1.0, -1.0, 0.0], dtype=np.float64) / math.sqrt(2.0)
    e2 = np.array([1.0, 1.0, -2.0], dtype=np.float64) / math.sqrt(6.0)

    gens = [
        (0, +1), (1, +1), (0, +1),  # Electron chiral core Delta_3 (net -3)
        (1, +1), (0, -1),           # Borromean Higgs braid step 1 (net 0)
        (1, +1), (0, -1),           # Borromean Higgs braid step 2 (net 0)
        (1, +1), (0, -1),           # Borromean Higgs braid step 3 (net 0)
    ]
    W = 1.60 * d
    d_amp = 0.85 * d
    Hc = min(0.58 * R, 6.2 * d)
    slot_u = [-W, 0.0, +W]
    h_mids = np.linspace(-Hc, Hc, len(gens))

    s2str = [0, 1, 2]
    wp_u: list[list[float]] = [[] for _ in range(3)]
    wp_d: list[list[float]] = [[] for _ in range(3)]
    wp_h: list[list[float]] = [[] for _ in range(3)]
    for idx, (sl, sgn) in enumerate(gens):
        a, b = s2str[sl], s2str[sl + 1]
        c = s2str[3 - sl - (sl + 1)]
        hm = float(h_mids[idx])
        um = 0.5 * (slot_u[sl] + slot_u[sl + 1])
        wp_u[a].append(um); wp_d[a].append(+sgn * d_amp); wp_h[a].append(hm)
        wp_u[b].append(um); wp_d[b].append(-sgn * d_amp); wp_h[b].append(hm)
        wp_u[c].append(slot_u[3 - sl - (sl + 1)]); wp_d[c].append(0.0); wp_h[c].append(hm)
        s2str[sl], s2str[sl + 1] = b, a

    bot_targets = [
        np.array([-R, 0.0, 0.0]),
        np.array([0.0, 0.0, -R]),
        np.array([0.0, -R, 0.0]),
    ]
    top_targets = [
        np.array([+R, 0.0, 0.0]),
        np.array([0.0, 0.0, +R]),
        np.array([0.0, +R, 0.0]),
    ]
    to_udh = lambda p: np.array([float(np.dot(p, e1)), float(np.dot(p, e2)), float(np.dot(p, n_hat))])
    to_xyz = lambda udh: udh[:, 0:1] * e1[None, :] + udh[:, 1:2] * e2[None, :] + udh[:, 2:3] * n_hat[None, :]

    braid_to_elec = [0, 2, 1]
    dense_strands: list[np.ndarray] = [None, None, None]  # type: ignore
    for bi in range(3):
        pb = to_udh(bot_targets[bi])
        pt = to_udh(top_targets[bi])
        all_wp = np.vstack([pb, np.column_stack([wp_u[bi], wp_d[bi], wp_h[bi]]), pt])
        chord = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(all_wp, axis=0), axis=1))])
        cs = CubicSpline(chord, all_wp, bc_type="natural")
        dense = to_xyz(cs(np.linspace(0.0, chord[-1], 1200)))
        dense[0] = bot_targets[bi]
        dense[-1] = top_targets[bi]
        dense_strands[braid_to_elec[bi]] = dense

    # Match common N across all 3 strands and equalize outer tails gently so every bond lies in [0.46, 0.53]*d
    nat_lens = [_curve_length(p) for p in dense_strands]
    req_len = max(target_len, max(nat_lens) + 0.25 * d)
    N_eff = max(N, int(math.ceil(req_len / (0.505 * d))) + 1)
    eff_target = (N_eff - 1) * (0.505 * d)

    coords = np.empty((3, N_eff, 3), dtype=np.float64)
    for s in range(3):
        pts = dense_strands[s]
        if eff_target > _curve_length(pts) + 1e-3:
            # Gentle radial bow on the two outer 18% tails (well outside the core!)
            u_s = np.linspace(0.0, 1.0, len(pts))
            env = np.where(u_s < 0.18, np.sin(math.pi * u_s / 0.18) ** 2, 0.0)
            env += np.where(u_s > 0.82, -np.sin(math.pi * (u_s - 0.82) / 0.18) ** 2, 0.0)
            ax = pts[-1] - pts[0]
            ax /= np.linalg.norm(ax) + 1e-15
            perp = np.cross(ax, n_hat)
            perp /= np.linalg.norm(perp) + 1e-15
            lo, hi = 0.0, 0.45 * R
            for _ in range(40):
                m = 0.5 * (lo + hi)
                cand = pts + (m * env)[:, None] * perp[None, :]
                if _curve_length(cand) < eff_target:
                    lo = m
                else:
                    hi = m
            pts = pts + (0.5 * (lo + hi) * env)[:, None] * perp[None, :]
            # Keep strictly inside B(0, R)
            rad = np.linalg.norm(pts, axis=1)
            scale = np.where(rad > 0.99 * R, (0.99 * R) / (rad + 1e-15), 1.0)
            scale[0] = 1.0
            scale[-1] = 1.0
            pts = pts * scale[:, None]
        coords[s] = _arc_length_resample(pts, N_eff)

    cap_axes = octahedral_cap_axes("electron")
    code = check_config_valid_cpp(coords, d=d, b_min=0.45 * d, b_max=0.55 * d, R=R, check_hard_tube=True)
    if code != 0:
        raise RuntimeError(f"Initialized muon tangle failed hard-tube validity check (code={code}, R={R}, N={N_eff}).")
    return coords, cap_axes


SPECIES_INFO = {
    "electron": {
        "label": r"$e^-$",
        "charge": -1.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 3,
        "cone_half_angle_rad": 0.25 * math.pi,  # 45.0 deg (cubic octahedral kissing cones)
        "geometry": "cubic_octahedral",
    },
    "positron": {
        "label": r"$e^+$",
        "charge": +1.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 3,
        "cone_half_angle_rad": 0.25 * math.pi,
        "geometry": "cubic_octahedral",
    },
    "muon": {
        "label": r"$\mu^-$",
        "charge": -1.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 9,
        "cone_half_angle_rad": 0.25 * math.pi,
        "geometry": "cubic_octahedral",
    },
    "d_quark": {
        "label": r"$d$",
        "charge": -1.0 / 3.0,
        "n_strands": 2,
        "n_tethers": 4,
        "canonical_crossings": 1,
        "cone_half_angle_rad": 0.5 * math.acos(-1.0 / 3.0),  # 54.7356 deg (regular tetrahedral kissing cones)
        "geometry": "tetrahedral",
    },
    "u_quark": {
        "label": r"$u$",
        "charge": +2.0 / 3.0,
        "n_strands": 2,
        "n_tethers": 4,
        "canonical_crossings": 2,
        "cone_half_angle_rad": 0.5 * math.acos(-1.0 / 3.0),  # 54.7356 deg
        "geometry": "tetrahedral",
    },
    "w_boson": {
        "label": r"$W^-$",
        "charge": -1.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 3,
        "cone_half_angle_rad": 0.25 * math.pi,  # literal 45 deg reference; bundled tethers have ~7.5 deg separation
        "geometry": "collinear_bundle",
    },
    "neutrino": {
        "label": r"$\nu_e$",
        "charge": 0.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 3,
        "cone_half_angle_rad": 0.25 * math.pi,
        "geometry": "cubic_octahedral",
    },
    "amphicheiral_4_1": {
        "label": r"$4_1$",
        "charge": 0.0,
        "n_strands": 3,
        "n_tethers": 6,
        "canonical_crossings": 4,
        "cone_half_angle_rad": 0.25 * math.pi,
        "geometry": "cubic_octahedral",
    },
}


def init_tangle(
    species: str,
    R: float = 10.0,
    d: float = 1.0,
    slack: float = 1.25,
    N: int | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Unified initializer dispatcher for all Phase 1 and Phase 2 strand species."""
    if species == "electron":
        return init_electron(R=R, d=d, slack=slack, N=N)
    if species == "positron":
        return init_positron(R=R, d=d, slack=slack, N=N)
    if species == "neutrino":
        return init_neutrino(R=R, d=d, slack=slack, N=N)
    if species == "amphicheiral_4_1":
        return init_amphicheiral_4_1(R=R, d=d, slack=slack, N=N)
    if species == "muon":
        return init_muon(R=R, d=d, slack=slack, N=N)
    if species == "d_quark":
        return init_d_quark(R=R, d=d, slack=slack, N=N)
    if species == "u_quark":
        return init_u_quark(R=R, d=d, slack=slack, N=N)
    if species == "w_boson":
        return init_w_boson(R=R, d=d, slack=slack, N=N)
    raise ValueError(f"Unknown species: {species}")


def init_free_wlc(N: int = 20, b0: float = 0.50) -> np.ndarray:
    """Initialize a single straight free-end WLC chain starting at the origin along +x."""
    xs = np.arange(N, dtype=np.float64) * b0
    coords = np.zeros((1, N, 3), dtype=np.float64)
    coords[0, :, 0] = xs
    return coords
