#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace strand {

struct Vec3 {
    double x, y, z;

    constexpr Vec3() : x(0.0), y(0.0), z(0.0) {}
    constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    inline Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    inline Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    inline Vec3 operator-() const { return {-x, -y, -z}; }
    inline Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    inline Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    inline Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    inline Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
};

inline Vec3 operator*(double s, const Vec3& v) { return {s * v.x, s * v.y, s * v.z}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2(const Vec3& v) { return dot(v, v); }
inline double norm(const Vec3& v) { return std::sqrt(norm2(v)); }

inline double clamp01(double v) {
    return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v);
}

// Exact 3D segment-segment closest approach (Ericson / Lumelsky clamped parametric solver).
// Handles skew, oblique, parallel, collinear, T/V junctions, near-parallel, and degenerate zero-length segments.
inline double segment_segment_closest_points(
    const Vec3& p1, const Vec3& q1,
    const Vec3& p2, const Vec3& q2,
    double& s, double& t,
    Vec3& c1, Vec3& c2
) {
    const double EPS = 1e-24;
    Vec3 d1 = q1 - p1;
    Vec3 d2 = q2 - p2;
    Vec3 r = p1 - p2;
    double a = dot(d1, d1);
    double e = dot(d2, d2);
    double f = dot(d2, r);

    if (a <= EPS && e <= EPS) {
        s = 0.0;
        t = 0.0;
        c1 = p1;
        c2 = p2;
        return norm2(c1 - c2);
    }
    if (a <= EPS) {
        s = 0.0;
        t = clamp01(f / e);
    } else {
        double c = dot(d1, r);
        if (e <= EPS) {
            t = 0.0;
            s = clamp01(-c / a);
        } else {
            double b = dot(d1, d2);
            double denom = a * e - b * b;
            // Relative parallel threshold handles near-parallel segments stably without precision loss.
            if (denom > 1e-18 * a * e) {
                s = clamp01((b * f - c * e) / denom);
            } else {
                // Parallel or nearly parallel: project endpoints of segment 2 onto segment 1
                // and pick the closest boundary combination.
                s = 0.0;
            }
            t = (b * s + f) / e;
            if (t < 0.0) {
                t = 0.0;
                s = clamp01(-c / a);
            } else if (t > 1.0) {
                t = 1.0;
                s = clamp01((b - c) / a);
            }
            // Extra refinement for near-parallel cases where s=0 gave a non-minimal parallel endpoint.
            if (denom <= 1e-18 * a * e) {
                double best_d2 = norm2((p1 + d1 * s) - (p2 + d2 * t));
                double best_s = s, best_t = t;
                // Check all 4 endpoint projections: s=0, s=1, t=0, t=1
                double cand_s[4] = {0.0, 1.0, clamp01(-c / a), clamp01((b - c) / a)};
                double cand_t[4] = {clamp01(f / e), clamp01((b + f) / e), 0.0, 1.0};
                for (int k = 0; k < 4; ++k) {
                    Vec3 x1 = p1 + d1 * cand_s[k];
                    Vec3 x2 = p2 + d2 * cand_t[k];
                    double d2_cand = norm2(x1 - x2);
                    if (d2_cand < best_d2) {
                        best_d2 = d2_cand;
                        best_s = cand_s[k];
                        best_t = cand_t[k];
                    }
                }
                s = best_s;
                t = best_t;
            }
        }
    }
    c1 = p1 + d1 * s;
    c2 = p2 + d2 * t;
    return norm2(c1 - c2);
}

inline double segment_segment_distance(
    const Vec3& p1, const Vec3& q1,
    const Vec3& p2, const Vec3& q2
) {
    double s, t;
    Vec3 c1, c2;
    return std::sqrt(segment_segment_closest_points(p1, q1, p2, q2, s, t, c1, c2));
}

// Helper: point-in-triangle test in 3D for a coplanar point p on triangle (v0, v1, v2).
inline bool point_in_triangle_coplanar(const Vec3& p, const Vec3& v0, const Vec3& v1, const Vec3& v2, double eps) {
    Vec3 e0 = v1 - v0;
    Vec3 e1 = v2 - v0;
    Vec3 v = p - v0;
    double d00 = dot(e0, e0);
    double d01 = dot(e0, e1);
    double d11 = dot(e1, e1);
    double d20 = dot(v, e0);
    double d21 = dot(v, e1);
    double denom = d00 * d11 - d01 * d01;
    if (std::fabs(denom) <= 1e-24) {
        return false;
    }
    double inv = 1.0 / denom;
    double u = (d11 * d20 - d01 * d21) * inv;
    double w = (d00 * d21 - d01 * d20) * inv;
    return (u >= -eps) && (w >= -eps) && (u + w <= 1.0 + eps);
}

// Exact segment-triangle intersection test (Moller-Trumbore + coplanar edge/interior guard).
// Conservative on boundaries (eps = 1e-11) so grazing/vertex tunneling is always rejected.
inline bool segment_triangle_intersect(
    const Vec3& p0, const Vec3& p1,
    const Vec3& v0, const Vec3& v1, const Vec3& v2
) {
    const double EPS = 1e-11;
    const double PARALLEL_EPS = 1e-12;

    Vec3 e1 = v1 - v0;
    Vec3 e2 = v2 - v0;
    Vec3 n = cross(e1, e2);
    double n_len = norm(n);
    if (n_len <= 1e-15) {
        // Degenerate triangle (e.g., zero displacement): check segment distance to triangle edges
        double d0 = segment_segment_distance(p0, p1, v0, v1);
        double d1 = segment_segment_distance(p0, p1, v1, v2);
        double d2 = segment_segment_distance(p0, p1, v2, v0);
        return std::min({d0, d1, d2}) <= 1e-11;
    }

    Vec3 dir = p1 - p0;
    double dir_len = norm(dir);
    Vec3 pvec = cross(dir, e2);
    double det = dot(e1, pvec);

    if (std::fabs(det) > PARALLEL_EPS * n_len * std::max(dir_len, 1.0)) {
        double inv_det = 1.0 / det;
        Vec3 tvec = p0 - v0;
        double u = dot(tvec, pvec) * inv_det;
        if (u < -EPS || u > 1.0 + EPS) return false;

        Vec3 qvec = cross(tvec, e1);
        double v = dot(dir, qvec) * inv_det;
        if (v < -EPS || u + v > 1.0 + EPS) return false;

        double t = dot(e2, qvec) * inv_det;
        return (t >= -EPS && t <= 1.0 + EPS);
    }

    // Segment is parallel (or nearly parallel) to triangle plane: check distance to plane
    Vec3 n_hat = n / n_len;
    double dist0 = dot(p0 - v0, n_hat);
    double dist1 = dot(p1 - v0, n_hat);
    if (dist0 * dist1 > 0.0 && std::min(std::fabs(dist0), std::fabs(dist1)) > 1e-10) {
        return false;
    }
    // Project endpoints onto triangle plane and check interior or edge intersections
    Vec3 proj0 = p0 - n_hat * dist0;
    Vec3 proj1 = p1 - n_hat * dist1;
    if (point_in_triangle_coplanar(proj0, v0, v1, v2, 1e-9) ||
        point_in_triangle_coplanar(proj1, v0, v1, v2, 1e-9)) {
        return true;
    }
    double d_e0 = segment_segment_distance(proj0, proj1, v0, v1);
    double d_e1 = segment_segment_distance(proj0, proj1, v1, v2);
    double d_e2 = segment_segment_distance(proj0, proj1, v2, v0);
    return std::min({d_e0, d_e1, d_e2}) <= 1e-10;
}

// Discrete Gonzalez-Maddocks osculating-circle radius of curvature for 3 consecutive vertices.
// Returns +infinity for collinear segments.
inline double discrete_curvature_radius(const Vec3& p_prev, const Vec3& p_curr, const Vec3& p_next) {
    Vec3 e1 = p_curr - p_prev;
    Vec3 e2 = p_next - p_curr;
    Vec3 chord = p_next - p_prev;
    double a = norm(e1);
    double b = norm(e2);
    double c = norm(chord);
    double area2 = norm(cross(e1, e2)); // 2 * Triangle Area
    if (area2 <= 1e-15) {
        return 1e30;
    }
    return (a * b * c) / (2.0 * area2);
}

// Exact analytical Gauss linking integral between two straight 3D segments [a0, a1] and [b0, b1].
// Uses the solid-angle formula (Banchoff / Klenin-Langowski 2000, Eq. 16).
inline double segment_segment_gauss_linking(
    const Vec3& a0, const Vec3& a1,
    const Vec3& b0, const Vec3& b1
) {
    constexpr double FOUR_PI = 12.56637061435917295385;
    Vec3 r13 = b0 - a0;
    Vec3 r14 = b1 - a0;
    Vec3 r24 = b1 - a1;
    Vec3 r23 = b0 - a1;

    Vec3 n1 = cross(r13, r14);
    Vec3 n2 = cross(r14, r24);
    Vec3 n3 = cross(r24, r23);
    Vec3 n4 = cross(r23, r13);

    double l1 = norm(n1), l2 = norm(n2), l3 = norm(n3), l4 = norm(n4);
    if (l1 <= 1e-15 || l2 <= 1e-15 || l3 <= 1e-15 || l4 <= 1e-15) {
        return 0.0;
    }
    n1 = n1 / l1;
    n2 = n2 / l2;
    n3 = n3 / l3;
    n4 = n4 / l4;

    auto clamp11 = [](double v) { return v < -1.0 ? -1.0 : (v > 1.0 ? 1.0 : v); };
    double omega_star =
        std::asin(clamp11(dot(n1, n2))) +
        std::asin(clamp11(dot(n2, n3))) +
        std::asin(clamp11(dot(n3, n4))) +
        std::asin(clamp11(dot(n4, n1)));

    Vec3 da = a1 - a0;
    Vec3 db = b1 - b0;
    // Sign of det([a1 - a0, b1 - b0, a0 - b0]) = dot(cross(da, db), a0 - b0)
    // Standard Gauss integral: (1/4pi) \int\int (r_a - r_b) . (dr_a x dr_b) / |r_a - r_b|^3
    double triple = dot(a0 - b0, cross(da, db));
    double sgn = (triple >= 0.0) ? 1.0 : -1.0;
    return (sgn * omega_star) / FOUR_PI;
}

} // namespace strand
