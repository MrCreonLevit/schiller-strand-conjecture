"""Exact 3D geometry primitives: pure-NumPy references and ctypes bindings to libstrand_sim.so."""

from __future__ import annotations

import ctypes
import math
from pathlib import Path
from typing import Tuple

import numpy as np

_LIB_PATH = Path(__file__).resolve().parent.parent / "cpp" / "libstrand_sim.so"
_LIB: ctypes.CDLL | None = None


def get_lib() -> ctypes.CDLL:
    """Load and configure ctypes signatures for libstrand_sim.so."""
    global _LIB
    if _LIB is not None:
        return _LIB
    if not _LIB_PATH.exists():
        raise FileNotFoundError(
            f"Compiled shared library not found at {_LIB_PATH}. Run cpp/build.sh first."
        )
    lib = ctypes.CDLL(str(_LIB_PATH))

    c_dp = ctypes.POINTER(ctypes.c_double)
    c_u64p = ctypes.POINTER(ctypes.c_uint64)

    lib.cpp_segment_segment_closest.argtypes = [c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp]
    lib.cpp_segment_segment_closest.restype = ctypes.c_double

    lib.cpp_segment_triangle_intersect.argtypes = [c_dp, c_dp, c_dp, c_dp, c_dp]
    lib.cpp_segment_triangle_intersect.restype = ctypes.c_int

    lib.cpp_discrete_curvature_radius.argtypes = [c_dp, c_dp, c_dp]
    lib.cpp_discrete_curvature_radius.restype = ctypes.c_double

    lib.cpp_open_strand_linking.argtypes = [c_dp, ctypes.c_int, c_dp, ctypes.c_int]
    lib.cpp_open_strand_linking.restype = ctypes.c_double

    lib.cpp_closed_curve_writhe.argtypes = [c_dp, ctypes.c_int]
    lib.cpp_closed_curve_writhe.restype = ctypes.c_double

    lib.cpp_check_config_valid.argtypes = [
        c_dp, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, c_dp, ctypes.c_int,
    ]
    lib.cpp_check_config_valid.restype = ctypes.c_int

    lib.cpp_pairwise_distance_matrix.argtypes = [
        c_dp, ctypes.c_int, c_dp, ctypes.c_int, c_dp, c_dp, c_dp
    ]
    lib.cpp_pairwise_distance_matrix.restype = None

    lib.cpp_run_mcmc_batch.argtypes = [
        c_dp, c_dp,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, c_dp,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_u64p, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp, c_u64p,
    ]
    lib.cpp_run_mcmc_batch.restype = None

    lib.cpp_clasp_static_volume_grid.argtypes = [
        c_dp, ctypes.c_int, c_dp, ctypes.c_int, c_dp, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dp, c_dp, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        c_dp, c_dp, c_dp, c_dp, c_dp,
    ]
    lib.cpp_clasp_static_volume_grid.restype = None

    lib.cpp_clasp_dynamic_trajectories.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dp, c_dp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        c_dp, c_dp, c_dp, c_dp, c_dp,
    ]
    lib.cpp_clasp_dynamic_trajectories.restype = None

    lib.cpp_tighten_tangle.argtypes = [
        c_dp, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_uint64, ctypes.c_int,
        c_dp, c_dp,
    ]
    lib.cpp_tighten_tangle.restype = None

    _LIB = lib
    return _LIB


def _as_f64(arr: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(arr, dtype=np.float64)


def _ptr(arr: np.ndarray | None) -> ctypes.POINTER(ctypes.c_double):
    if arr is None:
        return ctypes.POINTER(ctypes.c_double)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


# --- C++ wrappers ---

def segment_segment_closest_cpp(
    p1: np.ndarray, q1: np.ndarray, p2: np.ndarray, q2: np.ndarray
) -> Tuple[float, float, float, np.ndarray, np.ndarray]:
    """C++ exact segment-segment closest points. Returns (dist, s, t, c1, c2)."""
    lib = get_lib()
    p1a, q1a, p2a, q2a = _as_f64(p1), _as_f64(q1), _as_f64(p2), _as_f64(q2)
    s = ctypes.c_double(0.0)
    t = ctypes.c_double(0.0)
    c1 = np.zeros(3, dtype=np.float64)
    c2 = np.zeros(3, dtype=np.float64)
    dist = lib.cpp_segment_segment_closest(
        _ptr(p1a), _ptr(q1a), _ptr(p2a), _ptr(q2a),
        ctypes.byref(s), ctypes.byref(t), _ptr(c1), _ptr(c2),
    )
    return float(dist), float(s.value), float(t.value), c1, c2


def segment_triangle_intersect_cpp(
    p0: np.ndarray, p1: np.ndarray, v0: np.ndarray, v1: np.ndarray, v2: np.ndarray
) -> bool:
    """C++ exact segment-triangle intersection test."""
    lib = get_lib()
    res = lib.cpp_segment_triangle_intersect(
        _ptr(_as_f64(p0)), _ptr(_as_f64(p1)),
        _ptr(_as_f64(v0)), _ptr(_as_f64(v1)), _ptr(_as_f64(v2)),
    )
    return bool(res)


def discrete_curvature_radius_cpp(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray) -> float:
    """C++ discrete circumradius of 3 consecutive vertices."""
    lib = get_lib()
    return float(lib.cpp_discrete_curvature_radius(_ptr(_as_f64(p0)), _ptr(_as_f64(p1)), _ptr(_as_f64(p2))))


def open_strand_linking_cpp(chain_a: np.ndarray, chain_b: np.ndarray) -> float:
    """C++ exact open-strand Gauss linking integral between two polylines."""
    lib = get_lib()
    a = _as_f64(chain_a)
    b = _as_f64(chain_b)
    return float(lib.cpp_open_strand_linking(_ptr(a), a.shape[0], _ptr(b), b.shape[0]))


def closed_curve_writhe_cpp(pts: np.ndarray) -> float:
    """C++ exact 3D Gauss writhe of a closed polygonal curve (N vertices, N segments)."""
    lib = get_lib()
    a = _as_f64(pts)
    return float(lib.cpp_closed_curve_writhe(_ptr(a), a.shape[0]))


def pairwise_distance_matrix_cpp(
    chain_a: np.ndarray, chain_b: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact (M_A, M_B) segment-segment distance matrix and parametric coords (s, t)."""
    lib = get_lib()
    a = _as_f64(chain_a)
    b = _as_f64(chain_b)
    ma, mb = a.shape[0] - 1, b.shape[0] - 1
    out_d = np.empty((ma, mb), dtype=np.float64)
    out_s = np.empty((ma, mb), dtype=np.float64)
    out_t = np.empty((ma, mb), dtype=np.float64)
    lib.cpp_pairwise_distance_matrix(
        _ptr(a), a.shape[0], _ptr(b), b.shape[0],
        _ptr(out_d), _ptr(out_s), _ptr(out_t),
    )
    return out_d, out_s, out_t


def check_config_valid_cpp(
    coords: np.ndarray,
    d: float = 1.0,
    b_min: float = 0.45,
    b_max: float = 0.55,
    R: float = 10.0,
    oblate_gamma: float = 1.0,
    boost_axis: np.ndarray | None = None,
    check_hard_tube: bool = True,
) -> int:
    """Brute-force O(M^2) configuration validity check. Returns 0 if valid."""
    lib = get_lib()
    c = _as_f64(coords)
    ba = _as_f64(np.array([0.0, 0.0, 1.0]) if boost_axis is None else boost_axis)
    return int(lib.cpp_check_config_valid(
        _ptr(c), c.shape[0], c.shape[1],
        d, b_min, b_max, R, oblate_gamma, _ptr(ba), int(check_hard_tube),
    ))


# --- Pure-NumPy reference implementations (for exact parity testing) ---

def _clamp01(v: float) -> float:
    return 0.0 if v < 0.0 else (1.0 if v > 1.0 else v)


def segment_segment_closest_np(
    p1: np.ndarray, q1: np.ndarray, p2: np.ndarray, q2: np.ndarray
) -> Tuple[float, float, float, np.ndarray, np.ndarray]:
    """Pure-NumPy reference implementation of exact segment-segment closest points."""
    p1 = np.asarray(p1, dtype=np.float64)
    q1 = np.asarray(q1, dtype=np.float64)
    p2 = np.asarray(p2, dtype=np.float64)
    q2 = np.asarray(q2, dtype=np.float64)
    eps = 1e-24
    d1 = q1 - p1
    d2 = q2 - p2
    r = p1 - p2
    a = float(np.dot(d1, d1))
    e = float(np.dot(d2, d2))
    f = float(np.dot(d2, r))

    if a <= eps and e <= eps:
        return float(np.linalg.norm(p1 - p2)), 0.0, 0.0, p1.copy(), p2.copy()
    if a <= eps:
        s = 0.0
        t = _clamp01(f / e)
    else:
        c = float(np.dot(d1, r))
        if e <= eps:
            t = 0.0
            s = _clamp01(-c / a)
        else:
            b = float(np.dot(d1, d2))
            denom = a * e - b * b
            if denom > 1e-18 * a * e:
                s = _clamp01((b * f - c * e) / denom)
            else:
                s = 0.0
            t = (b * s + f) / e
            if t < 0.0:
                t = 0.0
                s = _clamp01(-c / a)
            elif t > 1.0:
                t = 1.0
                s = _clamp01((b - c) / a)
            if denom <= 1e-18 * a * e:
                cands = [
                    (0.0, _clamp01(f / e)),
                    (1.0, _clamp01((b + f) / e)),
                    (_clamp01(-c / a), 0.0),
                    (_clamp01((b - c) / a), 1.0),
                ]
                best_d2 = float(np.sum(((p1 + d1 * s) - (p2 + d2 * t)) ** 2))
                for cs, ct in cands:
                    d2_c = float(np.sum(((p1 + d1 * cs) - (p2 + d2 * ct)) ** 2))
                    if d2_c < best_d2:
                        best_d2 = d2_c
                        s, t = cs, ct
    c1 = p1 + d1 * s
    c2 = p2 + d2 * t
    return float(np.linalg.norm(c1 - c2)), float(s), float(t), c1, c2


def segment_triangle_intersect_np(
    p0: np.ndarray, p1: np.ndarray, v0: np.ndarray, v1: np.ndarray, v2: np.ndarray
) -> bool:
    """Pure-NumPy reference implementation of exact segment-triangle intersection."""
    p0 = np.asarray(p0, dtype=np.float64)
    p1 = np.asarray(p1, dtype=np.float64)
    v0 = np.asarray(v0, dtype=np.float64)
    v1 = np.asarray(v1, dtype=np.float64)
    v2 = np.asarray(v2, dtype=np.float64)
    eps = 1e-11
    e1 = v1 - v0
    e2 = v2 - v0
    n = np.cross(e1, e2)
    n_len = float(np.linalg.norm(n))
    if n_len <= 1e-15:
        d0 = segment_segment_closest_np(p0, p1, v0, v1)[0]
        d1 = segment_segment_closest_np(p0, p1, v1, v2)[0]
        d2 = segment_segment_closest_np(p0, p1, v2, v0)[0]
        return min(d0, d1, d2) <= 1e-11

    direction = p1 - p0
    dir_len = float(np.linalg.norm(direction))
    pvec = np.cross(direction, e2)
    det = float(np.dot(e1, pvec))
    if abs(det) > 1e-12 * n_len * max(dir_len, 1.0):
        inv_det = 1.0 / det
        tvec = p0 - v0
        u = float(np.dot(tvec, pvec)) * inv_det
        if u < -eps or u > 1.0 + eps:
            return False
        qvec = np.cross(tvec, e1)
        v = float(np.dot(direction, qvec)) * inv_det
        if v < -eps or u + v > 1.0 + eps:
            return False
        t = float(np.dot(e2, qvec)) * inv_det
        return -eps <= t <= 1.0 + eps

    n_hat = n / n_len
    dist0 = float(np.dot(p0 - v0, n_hat))
    dist1 = float(np.dot(p1 - v0, n_hat))
    if dist0 * dist1 > 0.0 and min(abs(dist0), abs(dist1)) > 1e-10:
        return False
    proj0 = p0 - n_hat * dist0
    proj1 = p1 - n_hat * dist1

    def in_tri(pt: np.ndarray) -> bool:
        d00 = float(np.dot(e1, e1))
        d01 = float(np.dot(e1, e2))
        d11 = float(np.dot(e2, e2))
        v = pt - v0
        d20 = float(np.dot(v, e1))
        d21 = float(np.dot(v, e2))
        denom = d00 * d11 - d01 * d01
        if abs(denom) <= 1e-24:
            return False
        u_ = (d11 * d20 - d01 * d21) / denom
        w_ = (d00 * d21 - d01 * d20) / denom
        return u_ >= -1e-9 and w_ >= -1e-9 and (u_ + w_) <= 1.0 + 1e-9

    if in_tri(proj0) or in_tri(proj1):
        return True
    d_e0 = segment_segment_closest_np(proj0, proj1, v0, v1)[0]
    d_e1 = segment_segment_closest_np(proj0, proj1, v1, v2)[0]
    d_e2 = segment_segment_closest_np(proj0, proj1, v2, v0)[0]
    return min(d_e0, d_e1, d_e2) <= 1e-10


def segment_segment_gauss_linking_np(
    a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray
) -> float:
    """Pure-NumPy reference implementation of Klenin-Langowski exact segment Gauss linking."""
    r13 = b0 - a0
    r14 = b1 - a0
    r24 = b1 - a1
    r23 = b0 - a1
    n1 = np.cross(r13, r14)
    n2 = np.cross(r14, r24)
    n3 = np.cross(r24, r23)
    n4 = np.cross(r23, r13)
    lens = [float(np.linalg.norm(v)) for v in (n1, n2, n3, n4)]
    if min(lens) <= 1e-15:
        return 0.0
    n1, n2, n3, n4 = n1 / lens[0], n2 / lens[1], n3 / lens[2], n4 / lens[3]
    omega = sum(
        math.asin(max(-1.0, min(1.0, float(np.dot(u, v)))))
        for u, v in ((n1, n2), (n2, n3), (n3, n4), (n4, n1))
    )
    triple = float(np.dot(a0 - b0, np.cross(a1 - a0, b1 - b0)))
    sgn = 1.0 if triple >= 0.0 else -1.0
    return (sgn * omega) / (4.0 * math.pi)


def open_strand_linking_np(chain_a: np.ndarray, chain_b: np.ndarray) -> float:
    total = 0.0
    for i in range(len(chain_a) - 1):
        for j in range(len(chain_b) - 1):
            total += segment_segment_gauss_linking_np(chain_a[i], chain_a[i + 1], chain_b[j], chain_b[j + 1])
    return total
