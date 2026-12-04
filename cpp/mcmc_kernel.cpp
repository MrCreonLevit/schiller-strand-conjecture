#include "geometry.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>

using namespace strand;

namespace {

// Deterministic SplitMix64 + Xoshiro256** PRNG
struct Rng {
    uint64_t s[4];

    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    explicit Rng(uint64_t seed) {
        uint64_t x = seed;
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    }

    static inline uint64_t rotl(const uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }

    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }

    inline double uniform01() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }

    inline int uniform_int(int n) {
        return static_cast<int>(uniform01() * n) % n;
    }

    inline Vec3 uniform_ball(double radius) {
        while (true) {
            double x = 2.0 * uniform01() - 1.0;
            double y = 2.0 * uniform01() - 1.0;
            double z = 2.0 * uniform01() - 1.0;
            if (x * x + y * y + z * z <= 1.0) {
                return {x * radius, y * radius, z * radius};
            }
        }
    }

    // Uniform sample inside spherical cap of half-angle alpha_max around unit vector u.
    // Strictly symmetric w.r.t. spherical surface-area measure dOmega.
    inline Vec3 uniform_spherical_cap(const Vec3& u, double alpha_max) {
        double cos_min = std::cos(alpha_max);
        double cos_theta = cos_min + (1.0 - cos_min) * uniform01();
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
        double phi = 2.0 * M_PI * uniform01();

        Vec3 ref = (std::fabs(u.x) < 0.9) ? Vec3(1.0, 0.0, 0.0) : Vec3(0.0, 1.0, 0.0);
        Vec3 e1 = cross(u, ref);
        e1 = e1 / norm(e1);
        Vec3 e2 = cross(u, e1);
        Vec3 res = u * cos_theta + (e1 * std::cos(phi) + e2 * std::sin(phi)) * sin_theta;
        return res / norm(res);
    }
};

// Rotate point p around axis (origin, axis_unit) by angle theta (Rodrigues formula).
inline Vec3 rotate_around_axis(const Vec3& p, const Vec3& origin, const Vec3& axis_unit, double cos_t, double sin_t) {
    Vec3 v = p - origin;
    return origin + v * cos_t + cross(axis_unit, v) * sin_t + axis_unit * (dot(axis_unit, v) * (1.0 - cos_t));
}

inline bool inside_boundary(const Vec3& p, double R, double oblate_gamma, const Vec3& boost_axis) {
    if (R <= 0.0) return true; // Unbounded free-chain test
    if (oblate_gamma <= 1.0 + 1e-12) {
        return norm2(p) <= R * R;
    }
    double p_par = dot(p, boost_axis);
    Vec3 p_perp = p - boost_axis * p_par;
    double gp = oblate_gamma * p_par;
    return (norm2(p_perp) + gp * gp) <= R * R;
}

// Fast spatial hash grid storing segment midpoints.
// Cell size >= d + 1.5*b_max + max_disp guarantees all colliding/swept segments lie in 27 neighbor cells.
struct SpatialGrid {
    static constexpr int NUM_BUCKETS = 4096;
    static constexpr int MASK = NUM_BUCKETS - 1;

    double inv_cell;
    int total_segs;
    int head[NUM_BUCKETS];
    std::vector<int> next;
    std::vector<int> prev;
    std::vector<int> bucket_of;

    void init(int n_segs, double cell_size) {
        inv_cell = 1.0 / cell_size;
        total_segs = n_segs;
        std::fill(head, head + NUM_BUCKETS, -1);
        next.assign(n_segs, -1);
        prev.assign(n_segs, -1);
        bucket_of.assign(n_segs, -1);
    }

    static inline int hash_cell(int ix, int iy, int iz) {
        uint32_t h = (static_cast<uint32_t>(ix) * 73856093u) ^
                     (static_cast<uint32_t>(iy) * 19349663u) ^
                     (static_cast<uint32_t>(iz) * 83492791u);
        return static_cast<int>(h & MASK);
    }

    inline void cell_coords(const Vec3& m, int& ix, int& iy, int& iz) const {
        ix = static_cast<int>(std::floor(m.x * inv_cell));
        iy = static_cast<int>(std::floor(m.y * inv_cell));
        iz = static_cast<int>(std::floor(m.z * inv_cell));
    }

    inline void insert(int seg_id, const Vec3& mid) {
        int ix, iy, iz;
        cell_coords(mid, ix, iy, iz);
        int b = hash_cell(ix, iy, iz);
        int h = head[b];
        next[seg_id] = h;
        prev[seg_id] = -1;
        if (h != -1) prev[h] = seg_id;
        head[b] = seg_id;
        bucket_of[seg_id] = b;
    }

    inline void update(int seg_id, const Vec3& mid) {
        int ix, iy, iz;
        cell_coords(mid, ix, iy, iz);
        int b_new = hash_cell(ix, iy, iz);
        int b_old = bucket_of[seg_id];
        if (b_new == b_old) return;

        // Remove from b_old
        if (b_old != -1) {
            int p = prev[seg_id];
            int n = next[seg_id];
            if (p != -1) next[p] = n;
            else head[b_old] = n;
            if (n != -1) prev[n] = p;
        }
        // Insert into b_new
        int h = head[b_new];
        next[seg_id] = h;
        prev[seg_id] = -1;
        if (h != -1) prev[h] = seg_id;
        head[b_new] = seg_id;
        bucket_of[seg_id] = b_new;
    }
};

struct ChainSim {
    int n_strands;
    int N;
    int n_segs_per_strand;
    double d, d2, r_min_curv;
    double b_min, b_max, b_min2, b_max2;
    double R;
    double kappa;
    int bc_type; // 0: pinned, 1: cone-sliding, 2: free-end WLC test (bead 0 pinned, N-1 free)
    double cos_alpha_cap;
    bool hard_tube;
    bool ccd;
    double oblate_gamma;
    Vec3 boost_axis;
    double delta_loc;
    double theta_max;
    double alpha_slide;

    std::vector<Vec3> pos;      // [n_strands * N]
    std::vector<Vec3> cap_axes; // [n_strands * 2]
    SpatialGrid grid;
    Rng rng;

    uint64_t att_loc = 0, acc_loc = 0;
    uint64_t att_crank = 0, acc_crank = 0;
    uint64_t att_slide = 0, acc_slide = 0;

    ChainSim(
        const double* init_coords,
        const double* cap_axes_in,
        int n_strands_, int N_,
        double d_, double b_min_, double b_max_, double R_, double kappa_,
        int bc_type_, double alpha_cap_, bool hard_tube_, bool ccd_,
        double oblate_gamma_, const double* boost_axis_in,
        double delta_loc_, double theta_max_, double alpha_slide_,
        uint64_t seed
    ) : n_strands(n_strands_), N(N_), n_segs_per_strand(N_ - 1),
        d(d_), d2(d_ * d_), r_min_curv(0.5 * d_),
        b_min(b_min_), b_max(b_max_), b_min2(b_min_ * b_min_), b_max2(b_max_ * b_max_),
        R(R_), kappa(kappa_), bc_type(bc_type_), cos_alpha_cap(std::cos(alpha_cap_)),
        hard_tube(hard_tube_), ccd(ccd_), oblate_gamma(oblate_gamma_),
        boost_axis(boost_axis_in[0], boost_axis_in[1], boost_axis_in[2]),
        delta_loc(delta_loc_), theta_max(theta_max_), alpha_slide(alpha_slide_),
        pos(n_strands_ * N_), cap_axes(n_strands_ * 2), rng(seed)
    {
        for (int i = 0; i < n_strands * N; ++i) {
            pos[i] = {init_coords[3 * i], init_coords[3 * i + 1], init_coords[3 * i + 2]};
        }
        if (cap_axes_in != nullptr) {
            for (int i = 0; i < n_strands * 2; ++i) {
                cap_axes[i] = {cap_axes_in[3 * i], cap_axes_in[3 * i + 1], cap_axes_in[3 * i + 2]};
            }
        }
        double bn = norm(boost_axis);
        if (bn > 1e-12) boost_axis = boost_axis / bn;
        else boost_axis = {0.0, 0.0, 1.0};

        if (hard_tube || ccd) {
            // Cell size >= d + 1.5*b_max + 0.5*d ensures all collisions & swept triangles are in 27 neighbors.
            double cell_size = std::max(2.0 * d, d + 1.5 * b_max + 0.5 * d);
            grid.init(n_strands * n_segs_per_strand, cell_size);
            for (int s = 0; s < n_strands; ++s) {
                for (int i = 0; i < n_segs_per_strand; ++i) {
                    int seg_id = s * n_segs_per_strand + i;
                    Vec3 mid = 0.5 * (at(s, i) + at(s, i + 1));
                    grid.insert(seg_id, mid);
                }
            }
        }
    }

    inline Vec3& at(int s, int i) { return pos[s * N + i]; }
    inline const Vec3& at(int s, int i) const { return pos[s * N + i]; }

    inline double bend_term(const Vec3& a, const Vec3& b, const Vec3& c) const {
        Vec3 e1 = b - a;
        Vec3 e2 = c - b;
        double l1 = norm(e1), l2 = norm(e2);
        if (l1 <= 1e-15 || l2 <= 1e-15) return 0.0;
        double cos_t = dot(e1, e2) / (l1 * l2);
        return kappa * (1.0 - cos_t);
    }

    double total_bending_energy() const {
        if (kappa == 0.0) return 0.0;
        double E = 0.0;
        for (int s = 0; s < n_strands; ++s) {
            for (int i = 1; i < N - 1; ++i) {
                E += bend_term(at(s, i - 1), at(s, i), at(s, i + 1));
            }
        }
        return E;
    }

    // Check segment (p, q) of strand s_a, index idx_a against all non-adjacent segments in 27 neighbor cells.
    // Excludes segments on strand s_a with index in [excl_lo, excl_hi].
    bool segment_collides_hard_tube(
        const Vec3& p, const Vec3& q,
        int s_a, int idx_a, int excl_lo, int excl_hi
    ) const {
        Vec3 mid = 0.5 * (p + q);
        int cx, cy, cz;
        grid.cell_coords(mid, cx, cy, cz);

        double min_x = std::min(p.x, q.x) - d;
        double max_x = std::max(p.x, q.x) + d;
        double min_y = std::min(p.y, q.y) - d;
        double max_y = std::max(p.y, q.y) + d;
        double min_z = std::min(p.z, q.z) - d;
        double max_z = std::max(p.z, q.z) + d;

        double s_par, t_par;
        Vec3 c1, c2;

        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    int b = SpatialGrid::hash_cell(cx + dx, cy + dy, cz + dz);
                    for (int seg_b = grid.head[b]; seg_b != -1; seg_b = grid.next[seg_b]) {
                        int s_b = seg_b / n_segs_per_strand;
                        int idx_b = seg_b - s_b * n_segs_per_strand;
                        if (s_b == s_a) {
                            if (idx_b >= excl_lo && idx_b <= excl_hi) continue;
                            if (std::abs(idx_b - idx_a) < 4) continue;
                        }
                        const Vec3& p2 = at(s_b, idx_b);
                        const Vec3& q2 = at(s_b, idx_b + 1);
                        // Fast AABB rejection
                        if (std::max(p2.x, q2.x) < min_x || std::min(p2.x, q2.x) > max_x) continue;
                        if (std::max(p2.y, q2.y) < min_y || std::min(p2.y, q2.y) > max_y) continue;
                        if (std::max(p2.z, q2.z) < min_z || std::min(p2.z, q2.z) > max_z) continue;

                        double dist2 = segment_segment_closest_points(p, q, p2, q2, s_par, t_par, c1, c2);
                        if (dist2 < d2) return true;
                    }
                }
            }
        }
        return false;
    }

    // Check swept triangle (v0, v1, v2) against all non-adjacent segments in 27 neighbor cells.
    bool triangle_intersects_segments(
        const Vec3& v0, const Vec3& v1, const Vec3& v2,
        int s_a, int excl_lo, int excl_hi
    ) const {
        Vec3 center = (v0 + v1 + v2) * (1.0 / 3.0);
        int cx, cy, cz;
        grid.cell_coords(center, cx, cy, cz);

        double min_x = std::min({v0.x, v1.x, v2.x}) - 1e-9;
        double max_x = std::max({v0.x, v1.x, v2.x}) + 1e-9;
        double min_y = std::min({v0.y, v1.y, v2.y}) - 1e-9;
        double max_y = std::max({v0.y, v1.y, v2.y}) + 1e-9;
        double min_z = std::min({v0.z, v1.z, v2.z}) - 1e-9;
        double max_z = std::max({v0.z, v1.z, v2.z}) + 1e-9;

        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    int b = SpatialGrid::hash_cell(cx + dx, cy + dy, cz + dz);
                    for (int seg_b = grid.head[b]; seg_b != -1; seg_b = grid.next[seg_b]) {
                        int s_b = seg_b / n_segs_per_strand;
                        int idx_b = seg_b - s_b * n_segs_per_strand;
                        if (s_b == s_a && idx_b >= excl_lo && idx_b <= excl_hi) continue;

                        const Vec3& p2 = at(s_b, idx_b);
                        const Vec3& q2 = at(s_b, idx_b + 1);
                        if (std::max(p2.x, q2.x) < min_x || std::min(p2.x, q2.x) > max_x) continue;
                        if (std::max(p2.y, q2.y) < min_y || std::min(p2.y, q2.y) > max_y) continue;
                        if (std::max(p2.z, q2.z) < min_z || std::min(p2.z, q2.z) > max_z) continue;

                        if (segment_triangle_intersect(p2, q2, v0, v1, v2)) return true;
                    }
                }
            }
        }
        return false;
    }

    void attempt_local_move() {
        att_loc++;
        int s = rng.uniform_int(n_strands);
        int i;
        if (bc_type == 2) {
            // Free-end WLC test: vertex 0 fixed, vertices 1..N-1 free
            i = 1 + rng.uniform_int(N - 1);
        } else {
            // Interior vertices 1..N-2
            if (N <= 2) return;
            i = 1 + rng.uniform_int(N - 2);
        }

        Vec3 old_p = at(s, i);
        Vec3 new_p = old_p + rng.uniform_ball(delta_loc);

        if (!inside_boundary(new_p, R, oblate_gamma, boost_axis)) return;

        // Bond length checks
        double l_prev2 = norm2(new_p - at(s, i - 1));
        if (l_prev2 < b_min2 || l_prev2 > b_max2) return;
        bool has_next = (i < N - 1);
        if (has_next) {
            double l_next2 = norm2(at(s, i + 1) - new_p);
            if (l_next2 < b_min2 || l_next2 > b_max2) return;
        }

        // Curvature checks (only when hard-tube thickness is enforced)
        if (hard_tube) {
            if (i >= 2 && discrete_curvature_radius(at(s, i - 2), at(s, i - 1), new_p) < r_min_curv) return;
            if (has_next && discrete_curvature_radius(at(s, i - 1), new_p, at(s, i + 1)) < r_min_curv) return;
            if (i <= N - 3 && discrete_curvature_radius(new_p, at(s, i + 1), at(s, i + 2)) < r_min_curv) return;
        }

        // Compute bending energy change BEFORE collision checks (cheap Metropolis rejection when kappa > 0)
        double dE = 0.0;
        if (kappa != 0.0) {
            if (i >= 2) {
                dE += bend_term(at(s, i - 2), at(s, i - 1), new_p)
                    - bend_term(at(s, i - 2), at(s, i - 1), old_p);
            }
            if (has_next) {
                dE += bend_term(at(s, i - 1), new_p, at(s, i + 1))
                    - bend_term(at(s, i - 1), old_p, at(s, i + 1));
            }
            if (i <= N - 3) {
                dE += bend_term(new_p, at(s, i + 1), at(s, i + 2))
                    - bend_term(old_p, at(s, i + 1), at(s, i + 2));
            }
            if (dE > 0.0 && rng.uniform01() >= std::exp(-dE)) return;
        }

        // Layer 1: Hard-tube exclusion for moved segments (i-1) and (i)
        if (hard_tube) {
            if (segment_collides_hard_tube(at(s, i - 1), new_p, s, i - 1, i - 2, i + 1)) return;
            if (has_next) {
                if (segment_collides_hard_tube(new_p, at(s, i + 1), s, i, i - 2, i + 2)) return;
            }
        }

        // Layer 2: Continuous swept-triangle collision check
        if (ccd) {
            if (triangle_intersects_segments(old_p, new_p, at(s, i - 1), s, i - 2, i)) return;
            if (has_next) {
                if (triangle_intersects_segments(old_p, new_p, at(s, i + 1), s, i - 1, i + 1)) return;
            }
        }

        // Accept
        at(s, i) = new_p;
        if (hard_tube || ccd) {
            grid.update(s * n_segs_per_strand + (i - 1), 0.5 * (at(s, i - 1) + new_p));
            if (has_next) {
                grid.update(s * n_segs_per_strand + i, 0.5 * (new_p + at(s, i + 1)));
            }
        }
        acc_loc++;
    }

    void attempt_crankshaft_move() {
        att_crank++;
        if (N < 3) return;
        int s = rng.uniform_int(n_strands);
        int max_small = std::min(12, N - 1);
        int max_large = std::min(64, N - 1);
        int span;
        if (max_large > max_small && rng.uniform01() < 0.25) {
            span = (max_small + 1) + rng.uniform_int(max_large - max_small); // in [13, max_large]
        } else {
            span = 2 + rng.uniform_int(max_small - 1); // in [2, max_small]
        }
        int i = rng.uniform_int(N - span);
        int j = i + span;

        Vec3 axis = at(s, j) - at(s, i);
        double axis_len = norm(axis);
        if (axis_len <= 1e-12) return;
        Vec3 axis_u = axis / axis_len;

        // Compute max perpendicular radius of interior beads (invariant under rotation -> exact detailed balance)
        double r_max = 0.0;
        for (int k = i + 1; k < j; ++k) {
            Vec3 v = at(s, k) - at(s, i);
            Vec3 perp = v - axis_u * dot(v, axis_u);
            double r = norm(perp);
            if (r > r_max) r_max = r;
        }
        double eff_theta_max = theta_max;
        if (ccd && r_max > 1e-12) {
            eff_theta_max = std::min(theta_max, (0.45 * d) / r_max);
        }
        double dtheta = (2.0 * rng.uniform01() - 1.0) * eff_theta_max;
        double cos_t = std::cos(dtheta);
        double sin_t = std::sin(dtheta);

        Vec3 rot_pts[65]; // span <= 64 -> at most 63 interior vertices
        int n_int = j - i - 1;
        for (int m = 0; m < n_int; ++m) {
            Vec3 rp = rotate_around_axis(at(s, i + 1 + m), at(s, i), axis_u, cos_t, sin_t);
            if (!inside_boundary(rp, R, oblate_gamma, boost_axis)) return;
            rot_pts[m] = rp;
        }

        // Curvature check at hinges i and j (interior bend angles are rigidly preserved)
        if (hard_tube) {
            if (i > 0 && discrete_curvature_radius(at(s, i - 1), at(s, i), rot_pts[0]) < r_min_curv) return;
            if (j < N - 1 && discrete_curvature_radius(rot_pts[n_int - 1], at(s, j), at(s, j + 1)) < r_min_curv) return;
        }

        // Bending energy change occurs ONLY at hinges i and j
        double dE = 0.0;
        if (kappa != 0.0) {
            if (i > 0) {
                dE += bend_term(at(s, i - 1), at(s, i), rot_pts[0])
                    - bend_term(at(s, i - 1), at(s, i), at(s, i + 1));
            }
            if (j < N - 1) {
                dE += bend_term(rot_pts[n_int - 1], at(s, j), at(s, j + 1))
                    - bend_term(at(s, j - 1), at(s, j), at(s, j + 1));
            }
            if (dE > 0.0 && rng.uniform01() >= std::exp(-dE)) return;
        }

        // Helper lambda to get rotated vertex position for k in [i, j]
        auto get_rot = [&](int k) -> const Vec3& {
            if (k == i) return at(s, i);
            if (k == j) return at(s, j);
            return rot_pts[k - i - 1];
        };

        // Layer 1: Hard-tube static exclusion for all moved segments k in [i, j-1]
        // Segments strictly inside [i, j-1] rotate rigidly together, so exclude [i, j-1] on same strand.
        if (hard_tube) {
            for (int k = i; k < j; ++k) {
                if (segment_collides_hard_tube(get_rot(k), get_rot(k + 1), s, k, i, j - 1)) return;
            }
        }

        // Layer 2: Continuous sub-stepped swept-triangle CCD
        if (ccd) {
            int n_sub = std::max(1, static_cast<int>(std::ceil((std::fabs(dtheta) * r_max) / (0.20 * d))));
            Vec3 prev_sub[65];
            for (int m = 0; m < n_int; ++m) prev_sub[m] = at(s, i + 1 + m);

            for (int sub = 1; sub <= n_sub; ++sub) {
                Vec3 curr_sub[65];
                if (sub == n_sub) {
                    for (int m = 0; m < n_int; ++m) curr_sub[m] = rot_pts[m];
                } else {
                    double frac = static_cast<double>(sub) / n_sub;
                    double ct = std::cos(dtheta * frac);
                    double st = std::sin(dtheta * frac);
                    for (int m = 0; m < n_int; ++m) {
                        curr_sub[m] = rotate_around_axis(at(s, i + 1 + m), at(s, i), axis_u, ct, st);
                    }
                }

                // Hinge segment i: triangle (x[i], prev_sub[0], curr_sub[0])
                if (triangle_intersects_segments(at(s, i), prev_sub[0], curr_sub[0], s, i - 1, j)) return;
                // Hinge segment j-1: triangle (x[j], prev_sub[n_int-1], curr_sub[n_int-1])
                if (triangle_intersects_segments(at(s, j), prev_sub[n_int - 1], curr_sub[n_int - 1], s, i - 1, j)) return;
                // Interior segments m -> m+1 sweep quad split into 2 triangles
                for (int m = 0; m < n_int - 1; ++m) {
                    if (triangle_intersects_segments(prev_sub[m], prev_sub[m + 1], curr_sub[m + 1], s, i - 1, j)) return;
                    if (triangle_intersects_segments(prev_sub[m], curr_sub[m + 1], curr_sub[m], s, i - 1, j)) return;
                }

                for (int m = 0; m < n_int; ++m) prev_sub[m] = curr_sub[m];
            }
        }

        // Accept
        for (int m = 0; m < n_int; ++m) {
            at(s, i + 1 + m) = rot_pts[m];
        }
        if (hard_tube || ccd) {
            for (int k = i; k < j; ++k) {
                grid.update(s * n_segs_per_strand + k, 0.5 * (at(s, k) + at(s, k + 1)));
            }
        }
        acc_crank++;
    }

    void attempt_slide_move() {
        att_slide++;
        int s = rng.uniform_int(n_strands);
        int end_idx = rng.uniform_int(2); // 0 -> bead 0, 1 -> bead N-1
        int v_idx = (end_idx == 0) ? 0 : (N - 1);
        int adj_idx = (end_idx == 0) ? 1 : (N - 2);
        int adj2_idx = (end_idx == 0) ? 2 : (N - 3);
        int seg_idx = (end_idx == 0) ? 0 : (N - 2);

        Vec3 old_p = at(s, v_idx);
        double r_old = norm(old_p);
        if (r_old <= 1e-12) return;
        Vec3 u_old = old_p / r_old;
        Vec3 u_new = rng.uniform_spherical_cap(u_old, alpha_slide);

        const Vec3& axis = cap_axes[s * 2 + end_idx];
        if (dot(u_new, axis) < cos_alpha_cap) return;

        Vec3 new_p = u_new * R;
        double l2 = norm2(new_p - at(s, adj_idx));
        if (l2 < b_min2 || l2 > b_max2) return;

        // Mutual endpoint distance check >= d
        if (hard_tube) {
            for (int os = 0; os < n_strands; ++os) {
                for (int oe = 0; oe < 2; ++oe) {
                    if (os == s && oe == end_idx) continue;
                    int ov = (oe == 0) ? 0 : (N - 1);
                    if (norm2(new_p - at(os, ov)) < d2) return;
                }
            }
            if (N >= 3 && discrete_curvature_radius(new_p, at(s, adj_idx), at(s, adj2_idx)) < r_min_curv) return;
        }

        double dE = 0.0;
        if (kappa != 0.0 && N >= 3) {
            dE = bend_term(new_p, at(s, adj_idx), at(s, adj2_idx))
               - bend_term(old_p, at(s, adj_idx), at(s, adj2_idx));
            if (dE > 0.0 && rng.uniform01() >= std::exp(-dE)) return;
        }

        int excl_lo = std::max(0, seg_idx - 2);
        int excl_hi = std::min(n_segs_per_strand - 1, seg_idx + 2);
        if (hard_tube) {
            Vec3 p_seg = (end_idx == 0) ? new_p : at(s, adj_idx);
            Vec3 q_seg = (end_idx == 0) ? at(s, adj_idx) : new_p;
            if (segment_collides_hard_tube(p_seg, q_seg, s, seg_idx, excl_lo, excl_hi)) return;
        }
        if (ccd) {
            int ccd_lo = std::max(0, seg_idx - 1);
            int ccd_hi = std::min(n_segs_per_strand - 1, seg_idx + 1);
            if (triangle_intersects_segments(old_p, new_p, at(s, adj_idx), s, ccd_lo, ccd_hi)) return;
        }

        at(s, v_idx) = new_p;
        if (hard_tube || ccd) {
            grid.update(s * n_segs_per_strand + seg_idx, 0.5 * (new_p + at(s, adj_idx)));
        }
        acc_slide++;
    }

    void run_sweep() {
        int n_moves = n_strands * N;
        double p_loc = (bc_type == 1) ? 0.60 : 0.67;
        double p_crank = (bc_type == 1) ? 0.30 : 0.33;
        for (int m = 0; m < n_moves; ++m) {
            double u = rng.uniform01();
            if (u < p_loc) {
                attempt_local_move();
            } else if (u < p_loc + p_crank) {
                attempt_crankshaft_move();
            } else {
                attempt_slide_move();
            }
        }
    }
};

} // namespace

extern "C" {

double cpp_segment_segment_closest(
    const double* p1, const double* q1,
    const double* p2, const double* q2,
    double* out_s, double* out_t,
    double* out_c1, double* out_c2
) {
    double s = 0.0, t = 0.0;
    Vec3 c1, c2;
    double dist2 = segment_segment_closest_points(
        {p1[0], p1[1], p1[2]}, {q1[0], q1[1], q1[2]},
        {p2[0], p2[1], p2[2]}, {q2[0], q2[1], q2[2]},
        s, t, c1, c2
    );
    if (out_s) *out_s = s;
    if (out_t) *out_t = t;
    if (out_c1) { out_c1[0] = c1.x; out_c1[1] = c1.y; out_c1[2] = c1.z; }
    if (out_c2) { out_c2[0] = c2.x; out_c2[1] = c2.y; out_c2[2] = c2.z; }
    return std::sqrt(dist2);
}

int cpp_segment_triangle_intersect(
    const double* p0, const double* p1,
    const double* v0, const double* v1, const double* v2
) {
    return segment_triangle_intersect(
        {p0[0], p0[1], p0[2]}, {p1[0], p1[1], p1[2]},
        {v0[0], v0[1], v0[2]}, {v1[0], v1[1], v1[2]}, {v2[0], v2[1], v2[2]}
    ) ? 1 : 0;
}

double cpp_discrete_curvature_radius(const double* p0, const double* p1, const double* p2) {
    return discrete_curvature_radius(
        {p0[0], p0[1], p0[2]}, {p1[0], p1[1], p1[2]}, {p2[0], p2[1], p2[2]}
    );
}

double cpp_open_strand_linking(const double* chainA, int nA, const double* chainB, int nB) {
    double total = 0.0;
    for (int i = 0; i < nA - 1; ++i) {
        Vec3 a0(chainA[3 * i], chainA[3 * i + 1], chainA[3 * i + 2]);
        Vec3 a1(chainA[3 * (i + 1)], chainA[3 * (i + 1) + 1], chainA[3 * (i + 1) + 2]);
        for (int j = 0; j < nB - 1; ++j) {
            Vec3 b0(chainB[3 * j], chainB[3 * j + 1], chainB[3 * j + 2]);
            Vec3 b1(chainB[3 * (j + 1)], chainB[3 * (j + 1) + 1], chainB[3 * (j + 1) + 2]);
            total += segment_segment_gauss_linking(a0, a1, b0, b1);
        }
    }
    return total;
}

double cpp_closed_curve_writhe(const double* pts, int n) {
    // pts has n vertices defining n closed segments (i -> (i+1)%n).
    // Writhe = sum_{i != j} Lk(e_i, e_j) = 2 * sum_{i < j} Lk(e_i, e_j).
    double total = 0.0;
    for (int i = 0; i < n; ++i) {
        int i1 = (i + 1) % n;
        Vec3 a0(pts[3 * i], pts[3 * i + 1], pts[3 * i + 2]);
        Vec3 a1(pts[3 * i1], pts[3 * i1 + 1], pts[3 * i1 + 2]);
        for (int j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1) continue; // adjacent across wrap
            int j1 = (j + 1) % n;
            Vec3 b0(pts[3 * j], pts[3 * j + 1], pts[3 * j + 2]);
            Vec3 b1(pts[3 * j1], pts[3 * j1 + 1], pts[3 * j1 + 2]);
            total += 2.0 * segment_segment_gauss_linking(a0, a1, b0, b1);
        }
    }
    return total;
}

// Brute-force O(M^2) validity check for parity tests and periodic validation.
// Returns 0 if valid, >0 error code otherwise:
// 1 = bond out of bounds, 2 = outside boundary, 3 = curvature < d/2, 4 = hard-tube overlap.
int cpp_check_config_valid(
    const double* coords,
    int n_strands, int N,
    double d, double b_min, double b_max, double R,
    double oblate_gamma, const double* boost_axis_in,
    int check_hard_tube
) {
    Vec3 ba(boost_axis_in[0], boost_axis_in[1], boost_axis_in[2]);
    double bn = norm(ba);
    if (bn > 1e-12) ba = ba / bn;
    else ba = {0.0, 0.0, 1.0};

    auto get = [&](int s, int i) -> Vec3 {
        int idx = (s * N + i) * 3;
        return {coords[idx], coords[idx + 1], coords[idx + 2]};
    };

    double d2 = d * d;
    for (int s = 0; s < n_strands; ++s) {
        for (int i = 0; i < N; ++i) {
            Vec3 p = get(s, i);
            if (!inside_boundary(p, R + 1e-9, oblate_gamma, ba)) return 2;
            if (i < N - 1) {
                double bl = norm(get(s, i + 1) - p);
                if (bl < b_min - 1e-9 || bl > b_max + 1e-9) return 1;
            }
            if (check_hard_tube && i > 0 && i < N - 1) {
                if (discrete_curvature_radius(get(s, i - 1), p, get(s, i + 1)) < 0.5 * d - 1e-9) return 3;
            }
        }
    }

    if (check_hard_tube) {
        double sp, tp;
        Vec3 c1, c2;
        for (int sa = 0; sa < n_strands; ++sa) {
            for (int ia = 0; ia < N - 1; ++ia) {
                Vec3 p1 = get(sa, ia), q1 = get(sa, ia + 1);
                for (int sb = sa; sb < n_strands; ++sb) {
                    int jb_start = (sb == sa) ? (ia + 4) : 0;
                    for (int ib = jb_start; ib < N - 1; ++ib) {
                        Vec3 p2 = get(sb, ib), q2 = get(sb, ib + 1);
                        double dist2 = segment_segment_closest_points(p1, q1, p2, q2, sp, tp, c1, c2);
                        if (dist2 < d2 - 1e-9) return 4;
                    }
                }
            }
        }
    }
    return 0;
}

// Compute full pairwise segment-segment distance matrix between two strands.
void cpp_pairwise_distance_matrix(
    const double* chainA, int nA,
    const double* chainB, int nB,
    double* out_dist, double* out_s, double* out_t
) {
    int mA = nA - 1;
    int mB = nB - 1;
    for (int i = 0; i < mA; ++i) {
        Vec3 p1(chainA[3 * i], chainA[3 * i + 1], chainA[3 * i + 2]);
        Vec3 q1(chainA[3 * (i + 1)], chainA[3 * (i + 1) + 1], chainA[3 * (i + 1) + 2]);
        for (int j = 0; j < mB; ++j) {
            Vec3 p2(chainB[3 * j], chainB[3 * j + 1], chainB[3 * j + 2]);
            Vec3 q2(chainB[3 * (j + 1)], chainB[3 * (j + 1) + 1], chainB[3 * (j + 1) + 2]);
            double s = 0.0, t = 0.0;
            Vec3 c1, c2;
            double d2 = segment_segment_closest_points(p1, q1, p2, q2, s, t, c1, c2);
            int idx = i * mB + j;
            out_dist[idx] = std::sqrt(d2);
            if (out_s) out_s[idx] = s;
            if (out_t) out_t[idx] = t;
        }
    }
}

// Run M chains in parallel using OpenMP.
// coords_inout: [n_chains, n_strands, N, 3] (updated in-place to final state)
// out_samples:  [n_chains, n_samples, n_strands, N, 3] (may be nullptr if n_samples == 0)
// out_energies: [n_chains, n_samples] (may be nullptr if n_samples == 0)
// out_stats:    [n_chains, 6] -> {att_loc, acc_loc, att_crank, acc_crank, att_slide, acc_slide}
void cpp_run_mcmc_batch(
    double* coords_inout,
    const double* cap_axes,
    int n_chains, int n_strands, int N,
    double d, double b_min, double b_max, double R, double kappa,
    int bc_type, double alpha_cap, int hard_tube, int ccd,
    double oblate_gamma, const double* boost_axis,
    double delta_loc, double theta_max, double alpha_slide,
    const uint64_t* seeds,
    int n_sweeps, int sample_interval,
    double* out_samples,
    double* out_energies,
    uint64_t* out_stats
) {
    int chain_stride = n_strands * N * 3;
    int n_samples = (sample_interval > 0 && out_samples != nullptr) ? (n_sweeps / sample_interval) : 0;

    #pragma omp parallel for schedule(static)
    for (int c = 0; c < n_chains; ++c) {
        ChainSim sim(
            coords_inout + static_cast<size_t>(c) * chain_stride,
            cap_axes,
            n_strands, N, d, b_min, b_max, R, kappa,
            bc_type, alpha_cap, (hard_tube != 0), (ccd != 0),
            oblate_gamma, boost_axis,
            delta_loc, theta_max, alpha_slide,
            seeds[c]
        );

        int s_idx = 0;
        for (int sw = 1; sw <= n_sweeps; ++sw) {
            sim.run_sweep();
            if (n_samples > 0 && (sw % sample_interval == 0) && s_idx < n_samples) {
                double* dst = out_samples + (static_cast<size_t>(c) * n_samples + s_idx) * chain_stride;
                for (int k = 0; k < n_strands * N; ++k) {
                    dst[3 * k] = sim.pos[k].x;
                    dst[3 * k + 1] = sim.pos[k].y;
                    dst[3 * k + 2] = sim.pos[k].z;
                }
                if (out_energies != nullptr) {
                    out_energies[static_cast<size_t>(c) * n_samples + s_idx] = sim.total_bending_energy();
                }
                s_idx++;
            }
        }

        // Write back final configuration
        double* dst_final = coords_inout + static_cast<size_t>(c) * chain_stride;
        for (int k = 0; k < n_strands * N; ++k) {
            dst_final[3 * k] = sim.pos[k].x;
            dst_final[3 * k + 1] = sim.pos[k].y;
            dst_final[3 * k + 2] = sim.pos[k].z;
        }
        if (out_stats != nullptr) {
            out_stats[6 * c + 0] = sim.att_loc;
            out_stats[6 * c + 1] = sim.acc_loc;
            out_stats[6 * c + 2] = sim.att_crank;
            out_stats[6 * c + 3] = sim.acc_crank;
            out_stats[6 * c + 4] = sim.att_slide;
            out_stats[6 * c + 5] = sim.acc_slide;
        }
    }
}

} // extern "C"
