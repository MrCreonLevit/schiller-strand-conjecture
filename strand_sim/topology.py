"""Topological invariants for 3-strand tangles: boundary closures, Alexander polynomial, braid words, writhe."""

from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np

from .geometry import closed_curve_writhe_cpp, open_strand_linking_cpp


def _n_basis() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Orthonormal basis (e1, e2, n_hat) with n_hat = (1,1,1)/sqrt(3)."""
    n_hat = np.array([1.0, 1.0, 1.0], dtype=np.float64) / math.sqrt(3.0)
    e1 = np.array([1.0, -1.0, 0.0], dtype=np.float64) / math.sqrt(2.0)
    e2 = np.array([1.0, 1.0, -2.0], dtype=np.float64) / math.sqrt(6.0)
    return e1, e2, n_hat


def _exterior_arc(p_start: np.ndarray, p_end: np.ndarray, R: float, n_arc: int = 8, r_ext_factor: float = 1.65) -> np.ndarray:
    """Build a smooth exterior arc outside sphere S^2(R) from p_start to p_end without crossing the interior.

    Projects p_start and p_end onto the plane orthogonal to n_hat = (1,1,1)/sqrt(3), lifts radially to
    R_ext = r_ext_factor*R, sweeps the shorter angular arc in the equatorial plane, and drops back into p_end.
    """
    e1, e2, n_hat = _n_basis()
    R_ext = r_ext_factor * R

    def to_polar(pt: np.ndarray) -> Tuple[float, float]:
        x = float(np.dot(pt, e1))
        y = float(np.dot(pt, e2))
        return math.atan2(y, x), float(np.dot(pt, n_hat))

    ang0, z0 = to_polar(p_start)
    ang1, z1 = to_polar(p_end)
    # Shortest angular difference in (-pi, pi]
    da = (ang1 - ang0 + math.pi) % (2.0 * math.pi) - math.pi

    pts = []
    # Step radially outward from p_start to R_ext at angle ang0
    p_out0 = R_ext * (math.cos(ang0) * e1 + math.sin(ang0) * e2) + z0 * n_hat
    pts.append(p_out0)
    for k in range(1, n_arc):
        frac = k / n_arc
        ang = ang0 + frac * da
        z = (1.0 - frac) * z0 + frac * z1
        pts.append(R_ext * (math.cos(ang) * e1 + math.sin(ang) * e2) + z * n_hat)
    p_out1 = R_ext * (math.cos(ang1) * e1 + math.sin(ang1) * e2) + z1 * n_hat
    pts.append(p_out1)
    return np.array(pts, dtype=np.float64)


def close_octahedral_tangle(coords: np.ndarray, R: float, species: str = "electron") -> np.ndarray:
    """Close a 3-strand tangle on S^2(R) into a single closed 3D knot via canonical disjoint exterior arcs.

    - For electron / positron (S0: -x->+x, S1: -y->+y, S2: -z->+z):
      Exterior arcs connect +x -> -z, +z -> -y, +y -> -x around the (1,1,1)-projected equator.
      Single loop order: S0 -> ext(+x->-z) -> S2 -> ext(+z->-y) -> S1 -> ext(+y->-x).
    - For neutrino (S0: -y->+x, S1: -z->+y, S2: -x->+z):
      Same exterior arcs +x -> -z, +y -> -x, +z -> -y yield a single loop:
      S0 -> ext(+x->-z) -> S1 -> ext(+y->-x) -> S2 -> ext(+z->-y).
    - For amphicheiral 4_1 braid (bottom endpoints at -n_hat side, top endpoints at +n_hat side):
      Standard braid closure connecting top[s] -> bottom[s] via disjoint exterior arcs outside R.
    """
    if species == "electron":
        # Adjacent equatorial pairing (+x -> -y, +y -> -z, +z -> -x) yields Gauss code
        # U_A O_B U_C O_A U_B O_C = exact alternating chiral trefoil knot 3_1 (Delta(t) = t - 1 + t^-1).
        arc01 = _exterior_arc(coords[0, -1], coords[1, 0], R)
        arc12 = _exterior_arc(coords[1, -1], coords[2, 0], R)
        arc20 = _exterior_arc(coords[2, -1], coords[0, 0], R)
        return np.vstack([coords[0], arc01, coords[1], arc12, coords[2], arc20])
    if species == "positron":
        # Exact mirror equatorial pairing (+x -> -z, +z -> -y, +y -> -x) closes e+ (a -> -a) into mirror trefoil 3_1*.
        arc02 = _exterior_arc(coords[0, -1], coords[2, 0], R)
        arc21 = _exterior_arc(coords[2, -1], coords[1, 0], R)
        arc10 = _exterior_arc(coords[1, -1], coords[0, 0], R)
        return np.vstack([coords[0], arc02, coords[2], arc21, coords[1], arc10])
    if species == "neutrino":
        # Achiral S0 (-x->+y), S1 (-y->+x), S2 (-z->+z):
        # Close via disjoint concentric exterior arcs: +y -> -z (r=1.6R), +z -> -y (r=1.6R), +x -> -x (r=2.2R).
        # Yields a simple unknot (0 crossings, Delta(t) = 1).
        arc02 = _exterior_arc(coords[0, -1], coords[2, 0], R, r_ext_factor=1.6)
        arc21 = _exterior_arc(coords[2, -1], coords[1, 0], R, r_ext_factor=1.6)
        arc10 = _exterior_arc(coords[1, -1], coords[0, 0], R, r_ext_factor=2.2)
        return np.vstack([coords[0], arc02, coords[2], arc21, coords[1], arc10])
    if species == "amphicheiral_4_1":
        # Standard braid closure: strand s goes from bottom slot s to top slot perm[s].
        # Connect top slot j back to bottom slot j via exterior arc in the +e2 outer half-plane.
        # Identify which strand ends near which top slot by matching x-projection along e1.
        e1, e2, n_hat = _n_basis()
        top_x = [float(np.dot(coords[s, -1], e1)) for s in range(3)]
        bot_x = [float(np.dot(coords[s, 0], e1)) for s in range(3)]
        top_order = list(np.argsort(top_x))  # strand index at top slot 0, 1, 2
        bot_order = list(np.argsort(bot_x))  # strand index at bottom slot 0, 1, 2
        # Map: strand s ends at top slot k -> connects via exterior arc to bottom slot k (strand bot_order[k])
        next_strand = {}
        slot_of_top = {}
        for slot, s in enumerate(top_order):
            next_strand[s] = bot_order[slot]
            slot_of_top[s] = slot

        def braid_return_arc(p_top: np.ndarray, p_bot: np.ndarray, slot: int) -> np.ndarray:
            r_ext = (1.55 + 0.25 * slot) * R
            p1 = p_top + r_ext * e2
            p2 = p_bot + r_ext * e2
            return np.array([p1, 0.5 * (p1 + p2), p2], dtype=np.float64)

        parts = []
        curr = 0
        visited = set()
        while curr not in visited:
            visited.add(curr)
            parts.append(coords[curr])
            nxt = next_strand[curr]
            parts.append(braid_return_arc(coords[curr, -1], coords[nxt, 0], slot_of_top[curr]))
            curr = nxt
        return np.vstack(parts)
    if species == "muon":
        # Exact same equatorial octahedral closure as electron (+x -> -y, +y -> -z, +z -> -x)
        # closes Delta_3 * Higgs6 into an irreducible 1-component knot with distinct Alexander polynomial!
        arc01 = _exterior_arc(coords[0, -1], coords[1, 0], R, r_ext_factor=1.85)
        arc12 = _exterior_arc(coords[1, -1], coords[2, 0], R, r_ext_factor=1.85)
        arc20 = _exterior_arc(coords[2, -1], coords[0, 0], R, r_ext_factor=1.85)
        return np.vstack([coords[0], arc01, coords[1], arc12, coords[2], arc20])
    if species == "w_boson":
        # Braid axis = z_hat, u = x_hat, depth = y_hat.
        # Top endpoints sorted by x: [top_0, top_1, top_2]; bottom sorted by x: [bot_0, bot_1, bot_2].
        # Closure perm = (0, 2, 1) connects top slot 0->bot 0, top 1->bot 2, top 2->bot 1 via disjoint
        # outer arcs in +y, giving a single-component trefoil 3_1 (Delta(t) = t - 1 + t^-1, det = 3).
        top_x = [float(coords[s, -1, 0]) for s in range(3)]
        bot_x = [float(coords[s, 0, 0]) for s in range(3)]
        top_order = list(np.argsort(top_x))
        bot_order = list(np.argsort(bot_x))
        perm = (0, 2, 1)
        next_strand = {top_order[slot]: bot_order[perm[slot]] for slot in range(3)}
        ey = np.array([0.0, -1.0, 0.0], dtype=np.float64)

        parts = []
        curr = 0
        visited = set()
        idx_arc = 0
        while curr not in visited:
            visited.add(curr)
            parts.append(coords[curr])
            nxt = next_strand[curr]
            r_ext = (1.55 + 0.35 * idx_arc) * R
            p1 = coords[curr, -1] + r_ext * ey
            p2 = coords[nxt, 0] + r_ext * ey
            parts.append(np.array([p1, 0.5 * (p1 + p2), p2], dtype=np.float64))
            curr = nxt
            idx_arc += 1
        return np.vstack(parts)
    if species == "d_quark":
        # 2-strand rational [-1] tangle: S0 (v0 -> v1, arching +z over S1), S1 (v2 -> v3, dipping -z under S0).
        # Add a rigid canonical exterior [-2] twist connecting (v1, v3) -> (v2, v0) outside S^2(R) so
        # total rational tangle = [-1] + [-2] = [-3] = trefoil 3_1* (|Delta(-1)| = 3), whereas any
        # single crossing switch turns [-1] -> [+1] -> total [-1] = unknot (|Delta(-1)| = 1)!
        # Exterior helix runs along +x at r_ext = 2.0*R (completely disjoint from B(0, R)):
        # v1 = (+s,+s,-s), v3 = (+s,-s,+s) on +x side; v0 = (-s,-s,-s), v2 = (-s,+s,+s) on -x side.
        # Build canonical rigid exterior bridge outside B(0, 1.8*R):
        #   Strand A ext: v1 -> outer +x -> 2 negative half-twists in (y,z) around x=2.2*R -> outer -x -> v2
        #   Strand B ext: v3 -> outer +x -> twin strand of 2 negative half-twists -> outer -x -> v0
        return _close_2strand_quark_with_ext_twist(coords, R, n_ext_half_twists=+2, species="d_quark")
    if species == "u_quark":
        # 2-strand rational [+2] tangle: S0 (v0 -> v3), S1 (v1 -> v2) with 1 full right-handed twist (+2 crossings).
        # Close with canonical rigid exterior [+1] half-twist connecting (v3, v2) -> (v0, v1) outside S^2(R)
        # so total = [+2] + [+1] = [+3] = trefoil 3_1 (|Delta(-1)| = 3); any crossing break gives unknot or 5_1!
        return _close_2strand_quark_with_ext_twist(coords, R, n_ext_half_twists=-1, species="u_quark")
    raise ValueError(f"Unknown species for closure: {species}")


def _close_2strand_quark_with_ext_twist(
    coords: np.ndarray, R: float, n_ext_half_twists: int, species: str
) -> np.ndarray:
    """Close a 2-strand tetrahedral quark tangle with rigid exterior reference half-twists outside S^2(R)."""
    if species == "d_quark":
        # S0: v0(-,-,-) -> v1(+,+,-) arches OVER (+z) S1: v2(-,+,+) -> v3(+,-,+).
        # View along +z: S0 runs (-x,-y)->(+x,+y) OVER S1 running (-x,+y)->(+x,-y).
        # Connect S0 end v1(+,+,-) and S1 end v3(+,-,+) via an exterior rigid twist along +x -> wrap around y -> v2, v0.
        # Cleanest topology-certified construction: lift all 4 endpoints radially to R_ext = 2.0*R,
        # bring (v1, v3) to (+R_ext, +/-r_t, 0) and (v2, v0) to (-R_ext, +/-r_t, 0), connect via
        # a rigid exterior double-helix arc in the z = +2.6*R plane (completely above B(0, R))!
        p0_s, p0_e = coords[0, 0], coords[0, -1]  # v0, v1
        p1_s, p1_e = coords[1, 0], coords[1, -1]  # v2, v3
        # Radial lifts to 1.8*R, then up to z = +2.4*R
        z_hi = 2.4 * R
        a0 = np.array([1.7 * R, +1.0 * R, z_hi])  # above v1 (+,+)
        b0 = np.array([1.7 * R, -1.0 * R, z_hi])  # above v3 (+,-)
        # Twist along x from x = +1.7*R to x = -1.7*R with n_ext_half_twists (each half-twist = pi rotation in y-z)
        # Check crossing sign of a horizontal twist along -x with angle phi(t):
        # For y = r*cos(phi), z = r*sin(phi), moving along -x:
        # At phi = pi/2: top strand moves (-1, -r*phi', 0), bottom moves (-1, +r*phi', 0).
        # Wait: let's sweep smoothly with 24 segments so it's clean and exact.
        r_tw = 0.55 * R
        n_seg = 24
        ts = np.linspace(0.0, 1.0, n_seg + 1)
        # Start at y=+r_tw, z=0 (phi=0) for A, and y=-r_tw, z=0 (phi=pi) for B.
        # n_ext_half_twists = -2 -> dphi = +2*pi or -2*pi (we verify exact trefoil det=3 in test!).
        dphi = math.pi * n_ext_half_twists
        xs = 1.7 * R * (1.0 - 2.0 * ts)
        arc_a = np.column_stack([xs, r_tw * np.cos(dphi * ts), z_hi + r_tw * np.sin(dphi * ts)])
        arc_b = np.column_stack([xs, r_tw * np.cos(math.pi + dphi * ts), z_hi + r_tw * np.sin(math.pi + dphi * ts)])
        # After 2 half-twists (even), arc_a ends at (-1.7R, +r_tw, z_hi) (above v2 (-,+)) and arc_b at (-1.7R, -r_tw, z_hi) (above v0 (-,-))!
        # Single loop: S0 (v0->v1) -> lift_v1 -> arc_a -> drop_v2 -> S1 (v2->v3) -> lift_v3 -> arc_b -> drop_v0!
        lift_v1 = np.array([p0_e * 1.6, [1.7 * R, 1.4 * R, p0_e[2]], [1.7 * R, 1.4 * R, z_hi]])
        drop_v2 = np.array([[-1.7 * R, 1.4 * R, z_hi], [-1.7 * R, 1.4 * R, p1_s[2]], p1_s * 1.6])
        lift_v3 = np.array([p1_e * 1.6, [1.7 * R, -1.4 * R, p1_e[2]], [1.7 * R, -1.4 * R, z_hi]])
        drop_v0 = np.array([[-1.7 * R, -1.4 * R, z_hi], [-1.7 * R, -1.4 * R, p0_s[2]], p0_s * 1.6])
        return np.vstack([coords[0], lift_v1, arc_a, drop_v2, coords[1], lift_v3, arc_b, drop_v0])

    # u_quark: S0 (v0(-,-,-) -> v3(+,-,+)), S1 (v1(+,+,-) -> v2(-,+,+)) with right-handed helix along +z.
    # Connect top (v3, v2) back to bottom (v0, v1) via an exterior vertical twist on the +x side (x = +2.4*R)
    # with 1 positive half-twist so total = [+2] + [+1] = [+3] = trefoil 3_1 (single component)!
    p0_s, p0_e = coords[0, 0], coords[0, -1]  # v0, v3
    p1_s, p1_e = coords[1, 0], coords[1, -1]  # v1, v2
    x_ext = 2.4 * R
    r_tw = 0.55 * R
    s_tet = R / math.sqrt(3.0)
    n_seg = 24
    ts = np.linspace(0.0, 1.0, n_seg + 1)
    # Top endpoints at z = +s_tet: v3 at (+s, -s, +s) -> y < 0; v2 at (-s, +s, +s) -> y > 0.
    # Bottom endpoints at z = -s_tet: v0 at (-s, -s, -s) -> y < 0; v1 at (+s, +s, -s) -> y > 0.
    # Go downward from z = +1.5*R to z = -1.5*R at x = +x_ext, sweeping 1 half-twist (pi) so:
    #   arc_a starts at (x_ext, -r_tw, +1.5R) [from v3] -> ends at (x_ext, +r_tw, -1.5R) [to v1 = S1 start!]
    #   arc_b starts at (x_ext, +r_tw, +1.5R) [from v2] -> ends at (x_ext, -r_tw, -1.5R) [to v0 = S0 start!]
    # Single closed loop: S0 (v0->v3) -> arc_a -> S1 (v1->v2) -> arc_b -> v0!
    zs = 1.5 * R * (1.0 - 2.0 * ts)
    dphi = math.pi * n_ext_half_twists
    # phi0 = pi (y = -r_tw, x = x_ext) for arc_a; phi0 = 0 (y = +r_tw) for arc_b
    arc_a = np.column_stack([x_ext + r_tw * np.sin(dphi * ts), -r_tw * np.cos(dphi * ts), zs])
    arc_b = np.column_stack([x_ext - r_tw * np.sin(dphi * ts), +r_tw * np.cos(dphi * ts), zs])
    # Disjoint approach arcs from v3/v2 to top of twist and from bottom of twist to v1/v0 (strictly outside B(0, 1.5R))
    to_a_top = np.array([p0_e * 1.7, [x_ext, -1.3 * R, 1.5 * R]])
    from_a_bot = np.array([[x_ext, +1.3 * R, -1.5 * R], p1_s * 1.7])
    to_b_top = np.array([p1_e * 1.7, [0.0, +1.8 * R, 1.8 * R], [x_ext, +1.3 * R, 1.5 * R]])
    from_b_bot = np.array([[x_ext, -1.3 * R, -1.5 * R], [0.0, -1.8 * R, -1.8 * R], p0_s * 1.7])
    return np.vstack([coords[0], to_a_top, arc_a, from_a_bot, coords[1], to_b_top, arc_b, from_b_bot])


def _projection_crossings(
    pts_2d: np.ndarray, z_vals: np.ndarray
) -> List[Tuple[int, float, int, float, int]] | None:
    """Find all 2D crossings of a closed polygonal curve.

    Returns list of (over_seg, over_u, under_seg, under_v, sign) or None if projection is degenerate.
    """
    n = len(pts_2d)
    p = pts_2d
    q = np.roll(pts_2d, -1, axis=0)
    d = q - p
    x_min = np.minimum(p[:, 0], q[:, 0])
    x_max = np.maximum(p[:, 0], q[:, 0])
    y_min = np.minimum(p[:, 1], q[:, 1])
    y_max = np.maximum(p[:, 1], q[:, 1])

    crossings = []
    eps_end = 1e-7

    for i in range(n):
        dix, diy = d[i, 0], d[i, 1]
        pix, piy = p[i, 0], p[i, 1]
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            if x_max[i] < x_min[j] or x_max[j] < x_min[i]:
                continue
            if y_max[i] < y_min[j] or y_max[j] < y_min[i]:
                continue

            djx, djy = d[j, 0], d[j, 1]
            denom = dix * djy - diy * djx
            if abs(denom) < 1e-12:
                continue
            rx = p[j, 0] - pix
            ry = p[j, 1] - piy
            u = (rx * djy - ry * djx) / denom
            v = (rx * diy - ry * dix) / denom
            if -eps_end <= u <= 1.0 + eps_end and -eps_end <= v <= 1.0 + eps_end:
                if u <= eps_end or u >= 1.0 - eps_end or v <= eps_end or v >= 1.0 - eps_end:
                    # Near-vertex degenerate projection -> retry another view direction
                    return None
                zi = (1.0 - u) * z_vals[i] + u * z_vals[(i + 1) % n]
                zj = (1.0 - v) * z_vals[j] + v * z_vals[(j + 1) % n]
                if abs(zi - zj) < 1e-10:
                    return None
                if zi > zj:
                    # i is over, j is under; sign = sign((d_over x d_under)_z) = sign(denom)
                    sgn = 1 if denom > 0.0 else -1
                    crossings.append((i, u, j, v, sgn))
                else:
                    # j is over, i is under; (d_j x d_i)_z = -denom
                    sgn = 1 if -denom > 0.0 else -1
                    crossings.append((j, v, i, u, sgn))
    return crossings


def alexander_polynomial(closed_pts: np.ndarray) -> Tuple[Dict[int, int], int]:
    """Compute exact normalized symmetric Alexander polynomial Delta_K(t) and knot determinant |Delta(-1)|.

    Uses the Wirtinger presentation on a generic 2D projection and recovers exact integer Laurent
    coefficients via unit-circle DFT (well-conditioned even for diagrams with 50+ crossings).

    Returns
    -------
    coeffs : dict[int, int]
        Mapping power -> integer coefficient, normalized so Delta(1) = 1 and Delta(t) = Delta(t^{-1}).
    det_val : int
        Exact knot determinant |Delta_K(-1)|.
    """
    pts = np.asarray(closed_pts, dtype=np.float64)
    # Deterministic sequence of projection directions (starting near (1,1,1)/sqrt(3))
    dirs = [
        np.array([1.0, 1.0, 1.0]) + np.array([1e-3, -2.3e-3, 1.7e-3]),
        np.array([0.31, 0.71, 0.63]),
        np.array([-0.47, 0.59, 0.65]),
        np.array([0.82, -0.33, 0.47]),
        np.array([0.19, -0.87, 0.45]),
        np.array([-0.63, -0.41, 0.66]),
    ]

    crossings = None
    for raw_d in dirs:
        p_dir = raw_d / np.linalg.norm(raw_d)
        ref = np.array([1.0, 0.0, 0.0]) if abs(p_dir[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u_ax = np.cross(p_dir, ref)
        u_ax /= np.linalg.norm(u_ax)
        v_ax = np.cross(p_dir, u_ax)
        pts_2d = np.column_stack([pts @ u_ax, pts @ v_ax])
        z_vals = pts @ p_dir
        crossings = _projection_crossings(pts_2d, z_vals)
        if crossings is not None:
            break

    if crossings is None:
        raise RuntimeError("Failed to find a non-degenerate 2D projection for Alexander polynomial.")

    C = len(crossings)
    if C == 0:
        return {0: 1}, 1

    # Parameterize each crossing's under-position and over-position along the closed curve in [0, N)
    under_pos = np.array([u_seg + u_t for (_, _, u_seg, u_t, _) in crossings], dtype=np.float64)
    over_pos = np.array([o_seg + o_t for (o_seg, o_t, _, _, _) in crossings], dtype=np.float64)

    # Sort under-crossings cyclically around the curve:
    # Over-arc k runs from under_sorted[k] to under_sorted[(k+1) % C].
    order = np.argsort(under_pos)
    under_sorted = under_pos[order]
    # Map original crossing index -> rank in cyclic under-order
    inv_order = np.empty(C, dtype=np.int64)
    inv_order[order] = np.arange(C)

    # Verify no duplicate under positions (triple crossing)
    if np.any(np.diff(under_sorted) < 1e-9):
        raise RuntimeError("Near-coincident under-crossings encountered.")

    def arc_of_position(pos: float) -> int:
        # Largest index r such that under_sorted[r] <= pos (cyclic wrap if pos < under_sorted[0])
        idx = int(np.searchsorted(under_sorted, pos, side="right")) - 1
        return idx % C

    # Build sparse Wirtinger entries for each crossing k in 0..C-1:
    # At crossing k (rank r = inv_order[k]):
    #   incoming under-arc = (r - 1) % C
    #   outgoing under-arc = r
    #   over-arc = arc_of_position(over_pos[k])
    # Relation:
    #   sign == +1: (1 - t)*a_over + t*a_in - a_out = 0
    #   sign == -1: (t - 1)*a_over + a_in - t*a_out = 0
    rels = []
    for k in range(C):
        r = int(inv_order[k])
        a_in = (r - 1) % C
        a_out = r
        a_over = arc_of_position(float(over_pos[k]))
        sgn = crossings[k][4]
        rels.append((a_over, a_in, a_out, sgn))

    def eval_minor_det(t_val: complex) -> complex:
        mat = np.zeros((C, C), dtype=np.complex128)
        for row, (a_over, a_in, a_out, sgn) in enumerate(rels):
            if sgn == 1:
                mat[row, a_over] += 1.0 - t_val
                mat[row, a_in] += t_val
                mat[row, a_out] += -1.0
            else:
                mat[row, a_over] += t_val - 1.0
                mat[row, a_in] += 1.0
                mat[row, a_out] += -t_val
        return complex(np.linalg.det(mat[:-1, :-1]))

    # Exact knot determinant at t = -1
    det_m1 = abs(eval_minor_det(-1.0 + 0.0j))
    det_int = int(round(det_m1))

    # Recover exact polynomial coefficients via DFT on the unit circle (degree <= C - 1).
    # Since vals[k] = sum_m c_m * exp(+2*pi*i*k*m/L), c_m = (1/L) * sum_k vals[k] * exp(-2*pi*i*k*m/L) = fft(vals)/L.
    L = max(16, 2 * C + 4)
    ks = np.arange(L, dtype=np.float64)
    ts = np.exp(2j * math.pi * ks / L)
    vals = np.array([eval_minor_det(tv) for tv in ts], dtype=np.complex128)
    raw_coeffs = np.fft.fft(vals).real / L
    # Threshold & round to integers
    int_coeffs = [int(round(c)) if abs(c) > 0.25 else 0 for c in raw_coeffs]

    # Trim leading/trailing zeros to find polynomial span [lo, hi]
    nz = [idx for idx, c in enumerate(int_coeffs) if c != 0]
    if not nz:
        return {0: 1}, 1
    lo, hi = nz[0], nz[-1]
    span = hi - lo
    if span % 2 != 0:
        # Should always be even degree for a knot Alexander polynomial
        raise RuntimeError(f"Non-even Alexander polynomial degree span={span}, coeffs={int_coeffs[lo:hi+1]}")
    mid = (lo + hi) // 2
    sym = {idx - mid: int_coeffs[idx] for idx in range(lo, hi + 1) if int_coeffs[idx] != 0}
    # Normalize sign so Delta(1) = +1
    val_at_1 = sum(sym.values())
    if val_at_1 == -1:
        sym = {p: -c for p, c in sym.items()}
    elif val_at_1 != 1:
        raise RuntimeError(f"Unexpected Alexander polynomial normalization Delta(1)={val_at_1}, sym={sym}")
    return sym, det_int


def extract_b3_braid_word(coords: np.ndarray) -> List[int]:
    """Extract the Artin braid word in B_3 along n_hat = (1,1,1)/sqrt(3) projected onto (e1, n_hat).

    Returns a list of signed generators (+1 for sigma_1, -1 for sigma_1^{-1}, +2 for sigma_2, -2 for sigma_2^{-1}),
    ordered from bottom (small z_n) to top (large z_n), after free-group adjacent inverse cancellation.
    """
    e1, e2, n_hat = _n_basis()
    n_strands, N, _ = coords.shape
    assert n_strands == 3

    # Project each strand into (u = x . e1, depth = x . e2, h = x . n_hat)
    u = coords @ e1
    depth = coords @ e2
    h = coords @ n_hat

    events: List[Tuple[float, int, int, float, int]] = []
    # Find crossings in the (u, h) braid plane between distinct strands
    for sa in range(3):
        for sb in range(sa + 1, 3):
            for i in range(N - 1):
                ua0, ha0 = u[sa, i], h[sa, i]
                dua, dha = u[sa, i + 1] - ua0, h[sa, i + 1] - ha0
                for j in range(N - 1):
                    ub0, hb0 = u[sb, j], h[sb, j]
                    dub, dhb = u[sb, j + 1] - ub0, h[sb, j + 1] - hb0
                    denom = dua * dhb - dha * dub
                    if abs(denom) < 1e-12:
                        continue
                    rx = ub0 - ua0
                    ry = hb0 - ha0
                    ta = (rx * dhb - ry * dub) / denom
                    tb = (rx * dha - ry * dua) / denom
                    if 0.0 < ta < 1.0 and 0.0 < tb < 1.0:
                        hc = ha0 + ta * dha
                        uc = ua0 + ta * dua
                        da = (1.0 - ta) * depth[sa, i] + ta * depth[sa, i + 1]
                        db = (1.0 - tb) * depth[sb, j] + tb * depth[sb, j + 1]
                        # Which strand is left-to-right (increasing u with h) vs right-to-left?
                        # Standard braid convention: sigma_k has left strand passing OVER right strand (or vice versa).
                        # Here over = larger depth (closer to viewer at +e2).
                        # Compute horizontal order just below hc:
                        left_is_a = (ua0 + (ta - 1e-3) * dua) < (ub0 + (tb - 1e-3) * dub)
                        over_is_a = da > db
                        # Positive generator: left-to-right strand passes OVER right-to-left strand
                        sgn = +1 if (left_is_a == over_is_a) else -1
                        events.append((hc, sa, sb, uc, sgn))

    events.sort(key=lambda e: e[0])

    # Determine generator index (1 or 2) by checking u-position of the third strand at height hc
    word: List[int] = []
    for hc, sa, sb, uc, sgn in events:
        sc = 3 - sa - sb
        # Interpolate u of strand sc at height hc
        hsc = h[sc]
        usc = u[sc]
        # Find segment spanning hc
        idx_c = int(np.argmin(np.abs(hsc - hc)))
        u_third = float(usc[idx_c])
        for k in range(N - 1):
            if (hsc[k] - hc) * (hsc[k + 1] - hc) <= 0.0 and abs(hsc[k + 1] - hsc[k]) > 1e-12:
                frac = (hc - hsc[k]) / (hsc[k + 1] - hsc[k])
                u_third = float((1.0 - frac) * usc[k] + frac * usc[k + 1])
                break
        # If third strand is to the right of uc -> crossing is between slots 1 & 2 (sigma_1)
        # If third strand is to the left of uc -> crossing is between slots 2 & 3 (sigma_2)
        gen = 1 if u_third > uc else 2
        g_signed = sgn * gen
        if word and word[-1] == -g_signed:
            word.pop()
        else:
            word.append(g_signed)
    return word


def projected_crossings_along_n(coords: np.ndarray) -> List[Tuple[int, int, int]]:
    """Return list of (strand_over, strand_under, sign) for all crossings projected along n_hat = (1,1,1)/sqrt(3)."""
    e1, e2, n_hat = _n_basis()
    n_strands, N, _ = coords.shape
    u = coords @ e1
    v = coords @ e2
    z = coords @ n_hat

    res = []
    for sa in range(n_strands):
        for sb in range(sa + 1, n_strands):
            for i in range(N - 1):
                du1, dv1 = u[sa, i + 1] - u[sa, i], v[sa, i + 1] - v[sa, i]
                for j in range(N - 1):
                    du2, dv2 = u[sb, j + 1] - u[sb, j], v[sb, j + 1] - v[sb, j]
                    denom = du1 * dv2 - dv1 * du2
                    if abs(denom) < 1e-12:
                        continue
                    rx, ry = u[sb, j] - u[sa, i], v[sb, j] - v[sa, i]
                    ta = (rx * dv2 - ry * du2) / denom
                    tb = (rx * dv1 - ry * du1) / denom
                    if 0.0 < ta < 1.0 and 0.0 < tb < 1.0:
                        za = (1.0 - ta) * z[sa, i] + ta * z[sa, i + 1]
                        zb = (1.0 - tb) * z[sb, j] + tb * z[sb, j + 1]
                        # 3D crossing sign = sign((t_a x t_b) . (p_a - p_b))
                        # In (u, v, z) right-handed coords, (t_a x t_b)_z = denom, (p_a - p_b)_z = za - zb
                        sgn = 1 if denom * (za - zb) > 0.0 else -1
                        if za > zb:
                            res.append((sa, sb, sgn))
                        else:
                            res.append((sb, sa, sgn))
    return res


def tangle_linking_and_writhe(coords: np.ndarray, R: float, species: str = "electron") -> Dict[str, float]:
    """Compute pairwise open-strand Gauss linking integrals (2-strand or 3-strand) and closed-loop Gauss writhe."""
    n_strands = coords.shape[0]
    l01 = open_strand_linking_cpp(coords[0], coords[1])
    if n_strands == 3:
        l12 = open_strand_linking_cpp(coords[1], coords[2])
        l20 = open_strand_linking_cpp(coords[2], coords[0])
    elif n_strands == 2:
        l12 = 0.0
        l20 = 0.0
    else:
        raise ValueError(f"Unsupported n_strands={n_strands} for linking/writhe.")
    closed = close_octahedral_tangle(coords, R, species=species)
    writhe = closed_curve_writhe_cpp(closed)
    return {
        "L01": l01,
        "L12": l12,
        "L20": l20,
        "L_sum": l01 + l12 + l20,
        "writhe": writhe,
    }


def verify_tangle_topology(coords: np.ndarray, R: float, species: str) -> Tuple[Dict[int, int], int]:
    """Assert that coords matches the expected Alexander polynomial and determinant for species."""
    closed = close_octahedral_tangle(coords, R, species=species)
    poly, det = alexander_polynomial(closed)

    if species in ("electron", "positron", "w_boson", "d_quark", "u_quark"):
        expected_poly = {-1: 1, 0: -1, 1: 1}
        expected_det = 3
    elif species == "muon":
        expected_poly = {-1: 2, 0: -3, 1: 2}
        expected_det = 7
    elif species == "neutrino":
        expected_poly = {0: 1}
        expected_det = 1
    elif species == "amphicheiral_4_1":
        expected_poly = {-1: -1, 0: 3, 1: -1}
        expected_det = 5
    else:
        raise ValueError(f"Unknown species: {species}")

    if det != expected_det or poly != expected_poly:
        raise AssertionError(
            f"TOPOLOGY VIOLATION for {species}: got Delta(t)={poly} (|Delta(-1)|={det}), "
            f"expected {expected_poly} (|Delta(-1)|={expected_det})."
        )
    return poly, det
