"""Tier 2 Verification: Exact 3D segment-segment distance, swept-triangle CCD, and C++/NumPy parity."""

import math
import numpy as np

from strand_sim.geometry import (
    discrete_curvature_radius_cpp,
    open_strand_linking_cpp,
    open_strand_linking_np,
    segment_segment_closest_cpp,
    segment_segment_closest_np,
    segment_triangle_intersect_cpp,
    segment_triangle_intersect_np,
)


def test_segment_segment_12_analytic_cases():
    cases = [
        # 1. Perpendicular skew
        ([0, 0, 0], [2, 0, 0], [1, -1, 3], [1, 1, 3], 3.0),
        # 2. Oblique skew (45 deg)
        ([-1, -1, 0], [1, 1, 0], [-1, 1, 2], [1, -1, 2], 2.0),
        # 3. Parallel separated
        ([0, 0, 0], [2, 0, 0], [0, 3, 0], [2, 3, 0], 3.0),
        # 4. Parallel partially overlapping shifted
        ([0, 0, 0], [2, 0, 0], [1, 4, 0], [5, 4, 0], 4.0),
        # 5. Parallel disjoint along line
        ([0, 0, 0], [1, 0, 0], [3, 2, 0], [4, 2, 0], math.hypot(2.0, 2.0)),
        # 6. Collinear disjoint
        ([0, 0, 0], [1, 0, 0], [3, 0, 0], [5, 0, 0], 2.0),
        # 7. Collinear overlapping
        ([0, 0, 0], [3, 0, 0], [2, 0, 0], [5, 0, 0], 0.0),
        # 8. T-junction (vertex touching interior)
        ([0, 0, 0], [2, 0, 0], [1, 0, 0], [1, 2, 0], 0.0),
        # 9. V-junction (vertex touching vertex)
        ([0, 0, 0], [1, 1, 0], [0, 0, 0], [-1, 1, 0], 0.0),
        # 10. Near-parallel (theta = 1e-8)
        ([0, 0, 0], [2, 0, 0], [0, 1.5, 0], [2, 1.5 + 2e-8, 0], 1.5),
        # 11. Zero-length degenerate segment vs regular segment
        ([1, 2, 0], [1, 2, 0], [0, 0, 0], [2, 0, 0], 2.0),
        # 12. Both zero-length degenerate segments
        ([1, 2, 3], [1, 2, 3], [4, 6, 3], [4, 6, 3], 5.0),
    ]

    for idx, (p1, q1, p2, q2, expected) in enumerate(cases, start=1):
        d_cpp, s_cpp, t_cpp, c1_cpp, c2_cpp = segment_segment_closest_cpp(p1, q1, p2, q2)
        d_np, s_np, t_np, c1_np, c2_np = segment_segment_closest_np(p1, q1, p2, q2)
        assert abs(d_cpp - expected) < 1e-11, f"Case {idx} C++ mismatch: {d_cpp} vs {expected}"
        assert abs(d_np - expected) < 1e-11, f"Case {idx} NumPy mismatch: {d_np} vs {expected}"
        assert abs(d_cpp - d_np) < 1e-12, f"Case {idx} C++/NumPy parity mismatch: {d_cpp} vs {d_np}"
        assert abs(np.linalg.norm(c1_cpp - c2_cpp) - d_cpp) < 1e-12


def test_random_segment_distance_cpp_numpy_parity():
    rng = np.random.default_rng(2026)
    for _ in range(500):
        pts = rng.uniform(-5.0, 5.0, size=(4, 3))
        d_cpp, s_cpp, t_cpp, _, _ = segment_segment_closest_cpp(*pts)
        d_np, s_np, t_np, _, _ = segment_segment_closest_np(*pts)
        assert abs(d_cpp - d_np) < 1e-12
        assert abs(s_cpp - s_np) < 1e-11
        assert abs(t_cpp - t_np) < 1e-11


def test_swept_triangle_ccd_adversarial_tunneling():
    # Triangle swept by vertex moving from v0=(0,0,-1) to v1=(0,0,+1) with hinge v2=(-2,0,0)
    v0 = np.array([0.0, 0.0, -1.0])
    v1 = np.array([0.0, 0.0, +1.0])
    v2 = np.array([-2.0, 0.0, 0.0])

    # 1. Direct orthogonal piercing through triangle interior
    assert segment_triangle_intersect_cpp([-0.5, -1.0, 0.0], [-0.5, +1.0, 0.0], v0, v1, v2)
    assert segment_triangle_intersect_np([-0.5, -1.0, 0.0], [-0.5, +1.0, 0.0], v0, v1, v2)

    # 2. Tiny displacement tunneling right through another segment
    v0_s = np.array([0.0, 0.0, -1e-4])
    v1_s = np.array([0.0, 0.0, +1e-4])
    assert segment_triangle_intersect_cpp([-0.5, -1.0, 0.0], [-0.5, +1.0, 0.0], v0_s, v1_s, v2)

    # 3. Grazing the exact edge v0-v1
    assert segment_triangle_intersect_cpp([0.0, -1.0, 0.0], [0.0, +1.0, 0.0], v0, v1, v2)
    assert segment_triangle_intersect_np([0.0, -1.0, 0.0], [0.0, +1.0, 0.0], v0, v1, v2)

    # 4. Grazing vertex v2
    assert segment_triangle_intersect_cpp([-2.0, -1.0, 0.0], [-2.0, +1.0, 0.0], v0, v1, v2)

    # 5. Coplanar segment crossing triangle in y=0 plane
    assert segment_triangle_intersect_cpp([-1.0, 0.0, -2.0], [-0.2, 0.0, +2.0], v0, v1, v2)
    assert segment_triangle_intersect_np([-1.0, 0.0, -2.0], [-0.2, 0.0, +2.0], v0, v1, v2)

    # 6. Clearly disjoint segment (far in +x)
    assert not segment_triangle_intersect_cpp([1.0, -1.0, 0.0], [1.0, +1.0, 0.0], v0, v1, v2)
    assert not segment_triangle_intersect_np([1.0, -1.0, 0.0], [1.0, +1.0, 0.0], v0, v1, v2)

    # 7. Disjoint parallel plane (y = 0.5)
    assert not segment_triangle_intersect_cpp([-1.0, 0.5, -2.0], [-0.2, 0.5, +2.0], v0, v1, v2)
    assert not segment_triangle_intersect_np([-1.0, 0.5, -2.0], [-0.2, 0.5, +2.0], v0, v1, v2)


def test_curvature_and_gauss_linking_parity():
    # Circle of radius R=0.5 with 60-degree chords of length 0.5
    R = 0.5
    p0 = np.array([R, 0.0, 0.0])
    p1 = np.array([R * math.cos(math.pi / 3.0), R * math.sin(math.pi / 3.0), 0.0])
    p2 = np.array([R * math.cos(2.0 * math.pi / 3.0), R * math.sin(2.0 * math.pi / 3.0), 0.0])
    assert abs(discrete_curvature_radius_cpp(p0, p1, p2) - 0.5) < 1e-12

    # Two long perpendicular lines at z = +/- 0.5 -> Gauss linking approaches +/- 0.5
    L = 1000.0
    a = np.array([[-L, 0.0, 0.5], [L, 0.0, 0.5]])
    b = np.array([[0.0, -L, -0.5], [0.0, L, -0.5]])
    lk_cpp = open_strand_linking_cpp(a, b)
    lk_np = open_strand_linking_np(a, b)
    assert abs(lk_cpp - 0.5) < 1e-3
    assert abs(lk_cpp - lk_np) < 1e-12
