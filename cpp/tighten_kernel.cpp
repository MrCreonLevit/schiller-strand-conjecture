#include "geometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace strand;

namespace {

struct TightRng {
    uint64_t state;
    explicit TightRng(uint64_t s) : state(s ? s : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double uniform01() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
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
};

struct Tightener {
    int n_strands;
    int N;
    int n_segs_per_strand;
    double d, d2;
    double r_min_curv;
    double b_min, b_max;
    double R, R2;
    std::vector<Vec3> pos;
    TightRng rng;

    Tightener(
        const double* coords_in,
        int n_strands_, int N_,
        double d_, double r_min_curv_, double b_min_, double b_max_, double R_,
        uint64_t seed
    )
        : n_strands(n_strands_),
          N(N_),
          n_segs_per_strand(N_ - 1),
          d(d_),
          d2(d_ * d_),
          r_min_curv(r_min_curv_),
          b_min(b_min_),
          b_max(b_max_),
          R(R_),
          R2(R_ * R_),
          pos(static_cast<size_t>(n_strands_ * N_)),
          rng(seed) {
        for (int k = 0; k < n_strands * N; ++k) {
            pos[k] = Vec3(coords_in[3 * k], coords_in[3 * k + 1], coords_in[3 * k + 2]);
        }
    }

    inline Vec3& at(int s, int i) { return pos[s * N + i]; }
    inline const Vec3& at(int s, int i) const { return pos[s * N + i]; }

    // Exact geometric tube-adjacency check on the same strand:
    // On a curve with curvature radius R_curv >= d/2, two segments whose separating arc length
    // along the strand is < (pi/2)*d are protected from self-intersection by the curvature bound
    // itself (Gonzalez-Maddocks global radius of curvature); non-local hard-tube D >= d applies
    // to all pairs with arc separation >= 1.60*d (and to ALL inter-strand pairs).
    inline bool segs_adjacent(int s1, int i1, int s2, int i2) const {
        if (s1 != s2) return false;
        int lo = std::min(i1, i2);
        int hi = std::max(i1, i2);
        if (hi - lo <= 3) return true;
        double arc = 0.0;
        for (int k = lo + 1; k < hi; ++k) {
            arc += norm(at(s1, k + 1) - at(s1, k));
            if (arc >= 1.60 * d) return false;
        }
        return true;
    }

    inline bool curvature_ok_around(int s, int i, const Vec3& cand) const {
        if (r_min_curv <= 0.0) return true;
        auto get_p = [&](int idx) -> const Vec3& {
            return (idx == i) ? cand : at(s, idx);
        };
        for (int c = std::max(1, i - 1); c <= std::min(N - 2, i + 1); ++c) {
            double rc = discrete_curvature_radius(get_p(c - 1), get_p(c), get_p(c + 1));
            if (rc < r_min_curv) return false;
        }
        return true;
    }

    // Strict check of hard-tube non-overlap + swept-triangle CCD for moving vertex (s, i) from old_p -> new_p.
    bool move_valid(int s, int i, const Vec3& old_p, const Vec3& new_p) const {
        if (R > 0.0 && norm2(new_p) > R2) return false;

        const Vec3& p_prev = at(s, i - 1);
        const Vec3& p_next = at(s, i + 1);

        double l1 = norm(new_p - p_prev);
        double l2 = norm(p_next - new_p);
        if (l1 < b_min || l1 > b_max || l2 < b_min || l2 > b_max) return false;

        if (!curvature_ok_around(s, i, new_p)) return false;

        // Incident segments are (s, i-1): [p_prev, new_p] and (s, i): [new_p, p_next]
        // Swept triangles are (p_prev, old_p, new_p) and (p_next, old_p, new_p).
        // Bounding box of the two swept triangles + tube diameter d for fast pruning:
        double min_x = std::min({p_prev.x, p_next.x, old_p.x, new_p.x}) - d - 1e-6;
        double max_x = std::max({p_prev.x, p_next.x, old_p.x, new_p.x}) + d + 1e-6;
        double min_y = std::min({p_prev.y, p_next.y, old_p.y, new_p.y}) - d - 1e-6;
        double max_y = std::max({p_prev.y, p_next.y, old_p.y, new_p.y}) + d + 1e-6;
        double min_z = std::min({p_prev.z, p_next.z, old_p.z, new_p.z}) - d - 1e-6;
        double max_z = std::max({p_prev.z, p_next.z, old_p.z, new_p.z}) + d + 1e-6;

        for (int s2 = 0; s2 < n_strands; ++s2) {
            for (int j = 0; j < n_segs_per_strand; ++j) {
                if (s2 == s && (j == i - 1 || j == i)) continue;

                const Vec3& q0 = at(s2, j);
                const Vec3& q1 = at(s2, j + 1);

                // Fast AABB reject
                if ((q0.x < min_x && q1.x < min_x) || (q0.x > max_x && q1.x > max_x)) continue;
                if ((q0.y < min_y && q1.y < min_y) || (q0.y > max_y && q1.y > max_y)) continue;
                if ((q0.z < min_z && q1.z < min_z) || (q0.z > max_z && q1.z > max_z)) continue;

                double sp, tp;
                Vec3 c1, c2;
                if (!segs_adjacent(s, i - 1, s2, j)) {
                    double dist2 = segment_segment_closest_points(p_prev, new_p, q0, q1, sp, tp, c1, c2);
                    if (dist2 < d2) return false;
                    if (segment_triangle_intersect(q0, q1, p_prev, old_p, new_p)) return false;
                }
                if (!segs_adjacent(s, i, s2, j)) {
                    double dist2 = segment_segment_closest_points(new_p, p_next, q0, q1, sp, tp, c1, c2);
                    if (dist2 < d2) return false;
                    if (segment_triangle_intersect(q0, q1, p_next, old_p, new_p)) return false;
                }
            }
        }
        return true;
    }

    // Collect active contact outward unit normals for incident segments of vertex (s, i).
    void collect_contact_normals(int s, int i, double margin, std::vector<Vec3>& normals) const {
        normals.clear();
        const Vec3& p_prev = at(s, i - 1);
        const Vec3& p_curr = at(s, i);
        const Vec3& p_next = at(s, i + 1);
        double thresh = d + margin;
        double thresh2 = thresh * thresh;

        double min_x = std::min({p_prev.x, p_curr.x, p_next.x}) - thresh;
        double max_x = std::max({p_prev.x, p_curr.x, p_next.x}) + thresh;
        double min_y = std::min({p_prev.y, p_curr.y, p_next.y}) - thresh;
        double max_y = std::max({p_prev.y, p_curr.y, p_next.y}) + thresh;
        double min_z = std::min({p_prev.z, p_curr.z, p_next.z}) - thresh;
        double max_z = std::max({p_prev.z, p_curr.z, p_next.z}) + thresh;

        for (int s2 = 0; s2 < n_strands; ++s2) {
            for (int j = 0; j < n_segs_per_strand; ++j) {
                if (s2 == s && (j == i - 1 || j == i)) continue;
                const Vec3& q0 = at(s2, j);
                const Vec3& q1 = at(s2, j + 1);
                if ((q0.x < min_x && q1.x < min_x) || (q0.x > max_x && q1.x > max_x)) continue;
                if ((q0.y < min_y && q1.y < min_y) || (q0.y > max_y && q1.y > max_y)) continue;
                if ((q0.z < min_z && q1.z < min_z) || (q0.z > max_z && q1.z > max_z)) continue;

                double sp, tp;
                Vec3 c1, c2;
                if (!segs_adjacent(s, i - 1, s2, j)) {
                    double dist2 = segment_segment_closest_points(p_prev, p_curr, q0, q1, sp, tp, c1, c2);
                    if (dist2 < thresh2 && dist2 > 1e-20) {
                        Vec3 n = (c1 - c2) / std::sqrt(dist2);
                        normals.push_back(n);
                    }
                }
                if (!segs_adjacent(s, i, s2, j)) {
                    double dist2 = segment_segment_closest_points(p_curr, p_next, q0, q1, sp, tp, c1, c2);
                    if (dist2 < thresh2 && dist2 > 1e-20) {
                        Vec3 n = (c1 - c2) / std::sqrt(dist2);
                        normals.push_back(n);
                    }
                }
            }
        }
    }

    double total_length() const {
        double L = 0.0;
        for (int s = 0; s < n_strands; ++s) {
            for (int i = 0; i < n_segs_per_strand; ++i) {
                L += norm(at(s, i + 1) - at(s, i));
            }
        }
        return L;
    }

    void diagnostics(double& min_sep, double& min_rcurv, double& min_b, double& max_b) const {
        min_sep = 1e30;
        min_rcurv = 1e30;
        min_b = 1e30;
        max_b = 0.0;
        for (int s = 0; s < n_strands; ++s) {
            for (int i = 0; i < n_segs_per_strand; ++i) {
                double bl = norm(at(s, i + 1) - at(s, i));
                if (bl < min_b) min_b = bl;
                if (bl > max_b) max_b = bl;
            }
            for (int i = 1; i < N - 1; ++i) {
                double rc = discrete_curvature_radius(at(s, i - 1), at(s, i), at(s, i + 1));
                if (rc < min_rcurv) min_rcurv = rc;
            }
        }
        for (int s1 = 0; s1 < n_strands; ++s1) {
            for (int i1 = 0; i1 < n_segs_per_strand; ++i1) {
                const Vec3& p1 = at(s1, i1);
                const Vec3& q1 = at(s1, i1 + 1);
                for (int s2 = s1; s2 < n_strands; ++s2) {
                    int j_start = (s2 == s1) ? (i1 + 4) : 0;
                    for (int i2 = j_start; i2 < n_segs_per_strand; ++i2) {
                        if (segs_adjacent(s1, i1, s2, i2)) continue;
                        double sp, tp;
                        Vec3 c1, c2;
                        double dist2 = segment_segment_closest_points(p1, q1, at(s2, i2), at(s2, i2 + 1), sp, tp, c1, c2);
                        double dist = std::sqrt(dist2);
                        if (dist < min_sep) min_sep = dist;
                    }
                }
            }
        }
    }

    // One projected-gradient + tangential edge-equalization sweep over all interior vertices.
    int run_projected_gradient_sweep(double step_size, double eq_weight, double jitter_amp, bool reverse_order) {
        int accepted = 0;
        std::vector<Vec3> normals;
        normals.reserve(16);

        for (int s_idx = 0; s_idx < n_strands; ++s_idx) {
            int s = reverse_order ? (n_strands - 1 - s_idx) : s_idx;
            for (int k = 1; k < N - 1; ++k) {
                int i = reverse_order ? (N - 1 - k) : k;
                Vec3 p_old = at(s, i);
                const Vec3& p_prev = at(s, i - 1);
                const Vec3& p_next = at(s, i + 1);

                Vec3 e_prev = p_prev - p_old;
                Vec3 e_next = p_next - p_old;
                double l_prev = norm(e_prev);
                double l_next = norm(e_next);
                if (l_prev < 1e-12 || l_next < 1e-12) continue;

                // Exact negative gradient of total arc length: -grad L = u_prev + u_next
                Vec3 u_prev = e_prev / l_prev;
                Vec3 u_next = e_next / l_next;
                Vec3 grad = u_prev + u_next;

                // Pure tangential edge-equalization force (slides beads along curve without inflating length)
                Vec3 tangent = p_next - p_prev;
                double t_len = norm(tangent);
                if (t_len > 1e-12) {
                    Vec3 t_hat = tangent / t_len;
                    double imb = l_next - l_prev;
                    grad += t_hat * (eq_weight * imb / (0.5 * (l_prev + l_next) + 1e-12));
                }

                if (jitter_amp > 0.0) {
                    grad += rng.uniform_ball(jitter_amp);
                }

                double g_norm = norm(grad);
                if (g_norm < 1e-12) continue;

                // Project out any inward component violating nearby active contacts (margin tracks step_size -> exact contact!)
                double contact_margin = std::max(0.001 * d, 0.5 * step_size);
                collect_contact_normals(s, i, contact_margin, normals);
                Vec3 dir = grad;
                if (!normals.empty()) {
                    for (int pass = 0; pass < 4; ++pass) {
                        for (const Vec3& n : normals) {
                            double vn = dot(dir, n);
                            if (vn < 0.0) {
                                dir -= n * vn;
                            }
                        }
                    }
                }

                double d_norm = norm(dir);
                if (d_norm < 1e-12) continue;

                // Clamp raw displacement to <= step_size * min(1.0, d_norm)
                double scale = step_size;
                if (scale * d_norm > step_size) {
                    scale = step_size / d_norm;
                }

                double cur_scale = scale;
                bool ok = false;
                Vec3 p_new = p_old;
                for (int bt = 0; bt < 8; ++bt) {
                    p_new = p_old + dir * cur_scale;
                    if (move_valid(s, i, p_old, p_new)) {
                        // Only accept if it does not materially increase length when jitter_amp == 0
                        double old_loc_L = l_prev + l_next;
                        double new_loc_L = norm(p_new - p_prev) + norm(p_next - p_new);
                        if (jitter_amp > 0.0 || new_loc_L <= old_loc_L + 1e-5 * d) {
                            ok = true;
                            break;
                        }
                    }
                    cur_scale *= 0.5;
                }

                if (ok) {
                    at(s, i) = p_new;
                    accepted++;
                }
            }
        }
        return accepted;
    }

    // Pure tangential smoothing sweep along the existing polyline to equalize edge lengths cleanly
    // without moving segments laterally across contacts.
    void run_tangential_equalize_sweep(double relax = 0.25) {
        for (int s = 0; s < n_strands; ++s) {
            for (int i = 1; i < N - 1; ++i) {
                Vec3 p_old = at(s, i);
                const Vec3& p_prev = at(s, i - 1);
                const Vec3& p_next = at(s, i + 1);
                double l1 = norm(p_old - p_prev);
                double l2 = norm(p_next - p_old);
                double diff = l2 - l1;
                if (std::fabs(diff) < 1e-6 * d) continue;
                Vec3 seg_dir = (diff > 0.0) ? (p_next - p_old) / (l2 + 1e-15) : (p_prev - p_old) / (l1 + 1e-15);
                double shift = relax * 0.5 * std::fabs(diff);
                for (int bt = 0; bt < 4; ++bt) {
                    Vec3 cand = p_old + seg_dir * shift;
                    if (move_valid(s, i, p_old, cand)) {
                        at(s, i) = cand;
                        break;
                    }
                    shift *= 0.5;
                }
            }
        }
    }
};

} // namespace

extern "C" {

// Topology-preserving constrained tight-tangle ropelength minimizer.
// coords_inout: [n_strands, N, 3] updated in-place to the tightened configuration.
// out_L_history: length (n_sweeps / record_interval) recording total ropelength (may be nullptr).
// out_diag: [4] -> {final_L, min_sep, min_rcurv, max_bond} (may be nullptr).
void cpp_tighten_tangle(
    double* coords_inout,
    int n_strands, int N,
    double d, double r_min_curv, double b_min, double b_max, double R,
    int n_sweeps,
    double step_init, double step_final,
    double jitter_init,
    uint64_t seed,
    int record_interval,
    double* out_L_history,
    double* out_diag
) {
    Tightener opt(coords_inout, n_strands, N, d, r_min_curv, b_min, b_max, R, seed);
    int rec_idx = 0;
    int max_rec = (record_interval > 0 && out_L_history != nullptr) ? (n_sweeps / record_interval) : 0;

    for (int sw = 1; sw <= n_sweeps; ++sw) {
        double frac = static_cast<double>(sw - 1) / std::max(1, n_sweeps - 1);
        // Log-linear step decay from step_init -> step_final
        double step = step_init * std::pow(step_final / step_init, frac);
        // Annealing jitter decays to 0 over the first 25% of sweeps
        double jitter = (frac < 0.25) ? jitter_init * (1.0 - frac / 0.25) : 0.0;
        double eq_w = 0.35;

        opt.run_projected_gradient_sweep(step, eq_w, jitter, (sw % 2 == 0));
        if (sw % 10 == 0) {
            opt.run_tangential_equalize_sweep(0.25);
        }

        if (max_rec > 0 && (sw % record_interval == 0) && rec_idx < max_rec) {
            out_L_history[rec_idx++] = opt.total_length();
        }
    }

    for (int k = 0; k < n_strands * N; ++k) {
        coords_inout[3 * k] = opt.pos[k].x;
        coords_inout[3 * k + 1] = opt.pos[k].y;
        coords_inout[3 * k + 2] = opt.pos[k].z;
    }

    if (out_diag != nullptr) {
        double min_sep, min_rcurv, min_b, max_b;
        opt.diagnostics(min_sep, min_rcurv, min_b, max_b);
        out_diag[0] = opt.total_length();
        out_diag[1] = min_sep;
        out_diag[2] = min_rcurv;
        out_diag[3] = max_b;
    }
}

} // extern "C"
