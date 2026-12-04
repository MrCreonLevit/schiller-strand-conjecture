#include "geometry.hpp"

#include <cmath>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <omp.h>

using namespace strand;

namespace {

struct ClaspRng {
    uint64_t s[4];
    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit ClaspRng(uint64_t seed) {
        uint64_t x = seed;
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(x);
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform01() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double uniform(double a, double b) { return a + (b - a) * uniform01(); }
};

inline Vec3 rotate_axis(const Vec3& p, const Vec3& axis, double angle) {
    double c = std::cos(angle);
    double s = std::sin(angle);
    return p * c + cross(axis, p) * s + axis * (dot(axis, p) * (1.0 - c));
}

// Build orthonormal basis (e1, e2, k_hat) with k_hat along photon incidence direction.
inline void build_photon_frame(const Vec3& k_hat, Vec3& e1, Vec3& e2) {
    Vec3 ref = (std::fabs(k_hat.z) < 0.9) ? Vec3(0.0, 0.0, 1.0) : Vec3(1.0, 0.0, 0.0);
    e1 = cross(ref, k_hat);
    e1 = e1 / norm(e1);
    e2 = cross(k_hat, e1);
}

// Construct a 3D hard-tube Cantarella simple-clasp photon loop (n_pts vertices, piecewise linear)
// approaching from +k_hat toward center c_loop, with loop radius R_gamma, helicity h_gamma in {+1,-1},
// polarization angle psi, and tilt angle eta.
// The loop forms a helical Reidemeister-I U-clasp of diameter d with two straight asymptotic tails along +k_hat.
inline void build_photon_clasp(
    const Vec3& center, const Vec3& k_hat,
    double R_gamma, double d, int h_gamma,
    double psi, double tilt_x, double tilt_y,
    Vec3* pts, int& n_pts
) {
    Vec3 b1, b2;
    build_photon_frame(k_hat, b1, b2);
    double cp = std::cos(psi), sp = std::sin(psi);
    Vec3 u_loop = b1 * cp + b2 * sp;
    Vec3 v_loop = b2 * cp - b1 * sp;

    // Slight tilt of the loop plane relative to k_hat
    Vec3 axis_u = u_loop + k_hat * tilt_x;
    axis_u = axis_u / norm(axis_u);
    Vec3 axis_n = cross(k_hat, axis_u);
    double nl = norm(axis_n);
    if (nl < 1e-12) axis_n = v_loop;
    else axis_n = axis_n / nl;
    Vec3 axis_k = cross(axis_u, axis_n);
    axis_k = axis_k / norm(axis_k);
    // Apply secondary tilt along axis_n
    Vec3 n_eff = axis_n + axis_k * tilt_y;
    n_eff = n_eff / norm(n_eff);
    Vec3 k_eff = cross(axis_u, n_eff);
    k_eff = k_eff / norm(k_eff);

    // Build a 17-point (16-segment) Reidemeister-I clasp loop:
    // Incoming tail along +k_hat -> helical U-loop around center -> outgoing tail along +k_hat
    // Helical pitch offset along n_eff separates incoming and outgoing tails by 1.15*d >= d
    const int n_arc = 13; // arc from phi = -0.75*pi to +0.75*pi around the loop apex
    double pitch = h_gamma * 0.62 * d;
    double tail_len = R_gamma + 2.0 * d;

    n_pts = 0;
    // Incoming tail start
    double phi0 = -0.82 * M_PI;
    Vec3 p_in_join = center
        - k_eff * (R_gamma * std::cos(phi0))
        + axis_u * (R_gamma * std::sin(phi0))
        + n_eff * (pitch * (phi0 / M_PI));
    pts[n_pts++] = p_in_join + k_hat * tail_len;
    pts[n_pts++] = p_in_join + k_hat * (0.5 * tail_len);

    for (int m = 0; m < n_arc; ++m) {
        double frac = static_cast<double>(m) / (n_arc - 1);
        double phi = phi0 + frac * (1.64 * M_PI);
        // Apex at phi = 0 extends toward -k_eff (wrapping around the crossing)
        Vec3 p = center
            - k_eff * (R_gamma * std::cos(phi))
            + axis_u * (R_gamma * std::sin(phi))
            + n_eff * (pitch * (phi / M_PI));
        pts[n_pts++] = p;
    }

    double phi1 = +0.82 * M_PI;
    Vec3 p_out_join = center
        - k_eff * (R_gamma * std::cos(phi1))
        + axis_u * (R_gamma * std::sin(phi1))
        + n_eff * (pitch * (phi1 / M_PI));
    pts[n_pts++] = p_out_join + k_hat * (0.5 * tail_len);
    pts[n_pts++] = p_out_join + k_hat * tail_len;
}

// Minimum distance between a polyline (pts_a, n_a) and polyline (pts_b, n_b).
inline double polyline_min_distance(
    const Vec3* a, int na,
    const Vec3* b, int nb
) {
    double min_d2 = 1e30;
    double sp, tp;
    Vec3 c1, c2;
    for (int i = 0; i < na - 1; ++i) {
        for (int j = 0; j < nb - 1; ++j) {
            double d2 = segment_segment_closest_points(a[i], a[i + 1], b[j], b[j + 1], sp, tp, c1, c2);
            if (d2 < min_d2) min_d2 = d2;
        }
    }
    return std::sqrt(min_d2);
}

// Fast check: does polyline a stay at distance >= d from polyline b, AND come within engage_dist?
inline bool check_clasp_clearance_and_engagement(
    const Vec3* loop, int n_loop,
    const Vec3* s1, int n1,
    const Vec3* s2, int n2,
    double d, double engage_dist,
    double& min_d1, double& min_d2
) {
    double d2_thresh = d * d;
    double best1 = 1e30;
    double best2 = 1e30;
    double sp, tp;
    Vec3 c1, c2;

    for (int i = 0; i < n_loop - 1; ++i) {
        for (int j = 0; j < n1 - 1; ++j) {
            double dist2 = segment_segment_closest_points(loop[i], loop[i + 1], s1[j], s1[j + 1], sp, tp, c1, c2);
            if (dist2 < d2_thresh) return false;
            if (dist2 < best1) best1 = dist2;
        }
        for (int j = 0; j < n2 - 1; ++j) {
            double dist2 = segment_segment_closest_points(loop[i], loop[i + 1], s2[j], s2[j + 1], sp, tp, c1, c2);
            if (dist2 < d2_thresh) return false;
            if (dist2 < best2) best2 = dist2;
        }
    }
    min_d1 = std::sqrt(best1);
    min_d2 = std::sqrt(best2);
    // Clasp must actually engage the crossing (come within engage_dist of at least one strand)
    return std::min(min_d1, min_d2) <= engage_dist;
}

// Compute open-strand Gauss linking between two polylines.
inline double calc_linking(const Vec3* a, int na, const Vec3* b, int nb) {
    double total = 0.0;
    for (int i = 0; i < na - 1; ++i) {
        for (int j = 0; j < nb - 1; ++j) {
            total += segment_segment_gauss_linking(a[i], a[i + 1], b[j], b[j + 1]);
        }
    }
    return total;
}

} // namespace

extern "C" {

// Method A: Static Configuration-Space Steric Clasp Volume (Hit-and-Miss MC)
// Evaluates steric clasp admissibility on a grid of (beta, gamma) directions for a given target crossing
// defined by two polylines (s1, n1) and (s2, n2) plus optional extra spectator strand (s3, n3, may be nullptr).
//
// For each grid point g in [0, n_grid):
//   Samples n_samples_per_dir candidate 3D hard-tube Cantarella simple-clasp configurations arriving from
//   k_hat(beta[g], gamma[g]) with both helicities h_gamma in {+1, -1}, uniform polarization psi in [0, 2pi),
//   impact parameter inside disk of radius R_gamma + 0.5*d, and axial clasp depth in [-1.5*d, +1.5*d].
//
// Two complementary steric measures are computed simultaneously:
// 1. Local Cantarella clasp volume (sector-classified by incoming wedge vs complementary wedge, strictly
//    S_4 / M-symmetric at delta = pi/2):
//    - out_vol_local[g]: fraction of admissible engaged hard-tube clasps around the target crossing.
// 2. Saddle-deformed twist-transfer steric volume (explicitly testing untwisting vs over-twisting half-twist
//    saddle clearance around k_hat for helicity h_gamma):
//    - out_vol_d[g]: fraction of admissible untwisting (twist-decrease, |L'| < |L0|) clasps
//    - out_vol_i[g]: fraction of admissible over-twisting (twist-increase, |L'| > |L0|) clasps
//    - out_vol_sector_d[g]: admissible local clasps whose apex lies in the untwisting (acute) sector
//    - out_vol_sector_i[g]: admissible local clasps whose apex lies in the complementary (obtuse) sector
void cpp_clasp_static_volume_grid(
    const double* s1_in, int n1,
    const double* s2_in, int n2,
    const double* s3_in, int n3,
    double delta,
    double d, double R_gamma,
    const double* betas, const double* gammas, int n_grid,
    int n_samples_per_dir,
    uint64_t base_seed,
    double* out_vol_local,
    double* out_vol_sector_d,
    double* out_vol_sector_i,
    double* out_vol_saddle_d,
    double* out_vol_saddle_i
) {
    std::vector<Vec3> s1(n1), s2(n2), s3(n3);
    for (int i = 0; i < n1; ++i) s1[i] = {s1_in[3 * i], s1_in[3 * i + 1], s1_in[3 * i + 2]};
    for (int i = 0; i < n2; ++i) s2[i] = {s2_in[3 * i], s2_in[3 * i + 1], s2_in[3 * i + 2]};
    for (int i = 0; i < n3; ++i) s3[i] = {s3_in[3 * i], s3_in[3 * i + 1], s3_in[3 * i + 2]};

    double L0 = calc_linking(s1.data(), n1, s2.data(), n2);
    double abs_L0 = std::fabs(L0);
    double cos_half = std::cos(0.5 * delta);
    double sin_half = std::sin(0.5 * delta);
    double engage_dist = 2.0 * d;
    double d2_thresh = d * d;

    #pragma omp parallel for schedule(dynamic)
    for (int g = 0; g < n_grid; ++g) {
        ClaspRng rng(base_seed + static_cast<uint64_t>(g) * 0x9e3779b97f4a7c15ULL + 17ULL);
        double beta = betas[g];
        double gamma = gammas[g];
        Vec3 k_hat(std::cos(beta) * std::cos(gamma), std::sin(beta) * std::cos(gamma), std::sin(gamma));
        Vec3 e1, e2;
        build_photon_frame(k_hat, e1, e2);

        // Precompute the two helicity saddle deformations (h = -1 and h = +1) for this k_hat.
        // Rotate points on the incoming half-space (r . k_hat > 0) smoothly around k_hat by h * (pi/2).
        std::vector<Vec3> s1_def[2], s2_def[2];
        bool saddle_valid[2] = {false, false};
        int saddle_class[2] = {0, 0}; // +1 = twist decrease, -1 = twist increase

        for (int hi = 0; hi < 2; ++hi) {
            int h = (hi == 0) ? -1 : +1;
            s1_def[hi].resize(n1);
            s2_def[hi].resize(n2);
            double phi_max = h * (0.75 * M_PI);
            for (int i = 0; i < n1; ++i) {
                double xi = dot(s1[i], k_hat);
                double env = 0.5 * (1.0 + std::tanh(xi / (1.25 * d)));
                s1_def[hi][i] = rotate_axis(s1[i], k_hat, phi_max * env);
            }
            for (int i = 0; i < n2; ++i) {
                double xi = dot(s2[i], k_hat);
                double env = 0.5 * (1.0 + std::tanh(xi / (1.25 * d)));
                s2_def[hi][i] = rotate_axis(s2[i], k_hat, phi_max * env);
            }
            // Check hard-tube non-overlap between deformed s1 and s2
            double min_sep = polyline_min_distance(s1_def[hi].data(), n1, s2_def[hi].data(), n2);
            if (min_sep >= 0.98 * d) {
                saddle_valid[hi] = true;
                double L_def = calc_linking(s1_def[hi].data(), n1, s2_def[hi].data(), n2);
                if (std::fabs(L_def) < abs_L0 - 0.05 || (L_def * L0 < 0.0)) saddle_class[hi] = +1; // twist decrease
                else if (std::fabs(L_def) > abs_L0 + 0.05) saddle_class[hi] = -1;                 // twist increase
            }
        }

        uint64_t cnt_local = 0;
        uint64_t cnt_sec_d = 0;
        uint64_t cnt_sec_i = 0;
        uint64_t cnt_sad_d = 0;
        uint64_t cnt_sad_i = 0;

        Vec3 loop_pts[20];
        int n_loop = 0;

        for (int samp = 0; samp < n_samples_per_dir; ++samp) {
            // Stratified helicity: alternate h = -1 and h = +1 for exact variance reduction & symmetry
            int hi = samp & 1;
            int h_gamma = (hi == 0) ? -1 : +1;

            // Uniform point in impact disk of radius R_disk = R_gamma + 0.8*d
            double R_disk = R_gamma + 0.8 * d;
            double r_imp = R_disk * std::sqrt(rng.uniform01());
            double ang_imp = rng.uniform(0.0, 2.0 * M_PI);
            double z_imp = rng.uniform(-1.5 * d, 1.5 * d);
            Vec3 center = k_hat * z_imp + (e1 * std::cos(ang_imp) + e2 * std::sin(ang_imp)) * r_imp;

            double psi = rng.uniform(0.0, 2.0 * M_PI);
            double tilt_x = rng.uniform(-0.35, 0.35);
            double tilt_y = rng.uniform(-0.35, 0.35);

            build_photon_clasp(center, k_hat, R_gamma, d, h_gamma, psi, tilt_x, tilt_y, loop_pts, n_loop);

            // Check against spectator strand s3 (if present, e.g. Module 1 electron core cutout)
            bool hit_s3 = false;
            if (n3 >= 2) {
                double sp, tp;
                Vec3 c1, c2;
                for (int i = 0; i < n_loop - 1 && !hit_s3; ++i) {
                    for (int j = 0; j < n3 - 1; ++j) {
                        if (segment_segment_closest_points(loop_pts[i], loop_pts[i + 1], s3[j], s3[j + 1], sp, tp, c1, c2) < d2_thresh) {
                            hit_s3 = true;
                            break;
                        }
                    }
                }
            }
            if (hit_s3) continue;

            // 1. Local static clasp check against unperturbed crossing (s1, s2)
            double md1 = 0.0, md2 = 0.0;
            if (check_clasp_clearance_and_engagement(loop_pts, n_loop, s1.data(), n1, s2.data(), n2, d, engage_dist, md1, md2)) {
                cnt_local++;
                // Classify by whether the clasp apex engages the untwisting sector (|x|/cos(d/2) >= |y|/sin(d/2)
                // wait: cos(theta1)*cos(theta2) = (x*cos(d/2))^2 - (y*sin(d/2))^2 for the loop apex!)
                // Note: at delta = pi/2, cos(d/2) == sin(d/2) so x^2 >= y^2 and y^2 > x^2 are exact M-isometric images!
                // Using loop apex position (middle vertex of the U-clasp, index 2 + n_arc/2):
                const Vec3& apex = loop_pts[2 + 6];
                double term_d = std::fabs(apex.x) * cos_half;
                double term_i = std::fabs(apex.y) * sin_half;
                if (term_d >= term_i) cnt_sec_d++;
                else cnt_sec_i++;
            }

            // 2. Saddle-deformed twist-transfer steric clearance check
            if (saddle_valid[hi] && saddle_class[hi] != 0) {
                double sd1 = 0.0, sd2 = 0.0;
                if (check_clasp_clearance_and_engagement(
                        loop_pts, n_loop,
                        s1_def[hi].data(), n1, s2_def[hi].data(), n2,
                        d, engage_dist, sd1, sd2)) {
                    if (saddle_class[hi] > 0) cnt_sad_d++;
                    else cnt_sad_i++;
                }
            }
        }

        double inv_n = 1.0 / static_cast<double>(n_samples_per_dir);
        out_vol_local[g] = cnt_local * inv_n;
        out_vol_sector_d[g] = cnt_sec_d * inv_n;
        out_vol_sector_i[g] = cnt_sec_i * inv_n;
        out_vol_saddle_d[g] = cnt_sad_d * inv_n;
        out_vol_saddle_i[g] = cnt_sad_i * inv_n;
    }
}

// Method B: Dynamic Twist-Transfer Trajectory Sampling (Overdamped Hard-Tube MC)
// Runs n_trajs independent overdamped hard-tube trajectories of a flexible 2-strand skew crossing
// (25 beads/strand, pinned at r = 6d with opening angle delta and separation s) interacting with an
// incoming twisted hard-tube photon loop (radius R_gamma, helicity h_gamma in {+1,-1}, random psi)
// arriving along -k_hat(beta, gamma) from standoff L0 = R_gamma + 2.5d.
//
// Outputs per direction g:
//   out_pd_dyn[g]:       fraction of trajectories ending in twist-decrease (crossing sign switch / untwist)
//   out_pi_dyn[g]:       fraction of trajectories ending in twist-increase (double-crossing over-twist)
//   out_p_sector_d[g]:   fraction of twist-transfer events driven in the acute/parallel sector (cos_t1*cos_t2 > 0)
//   out_p_sector_i[g]:   fraction of twist-transfer events driven in the complementary sector (cos_t1*cos_t2 < 0)
//   out_pelastic[g]:     fraction of elastic / no-transfer trajectories
void cpp_clasp_dynamic_trajectories(
    double delta, double s_sep,
    double d, double R_gamma,
    const double* betas, const double* gammas, int n_grid,
    int n_trajs_per_dir,
    int n_steps,
    uint64_t base_seed,
    double* out_pd_dyn,
    double* out_pi_dyn,
    double* out_p_sector_d,
    double* out_p_sector_i,
    double* out_pelastic
) {
    const int N_strand = 25;
    const double L_strand = 12.0 * d;
    const double b0 = L_strand / (N_strand - 1); // 0.5*d
    const double b_min2 = (0.38 * d) * (0.38 * d);
    const double b_max2 = (0.68 * d) * (0.68 * d);
    const double d2 = d * d;

    const double cos_half = std::cos(0.5 * delta);
    const double sin_half = std::sin(0.5 * delta);
    Vec3 u1(cos_half, sin_half, 0.0);
    Vec3 u2(cos_half, -sin_half, 0.0);

    std::vector<Vec3> s1_init(N_strand), s2_init(N_strand);
    for (int i = 0; i < N_strand; ++i) {
        double t = -0.5 * L_strand + i * b0;
        s1_init[i] = u1 * t + Vec3(0.0, 0.0, +0.5 * s_sep);
        s2_init[i] = u2 * t + Vec3(0.0, 0.0, -0.5 * s_sep);
    }
    double L12_init = calc_linking(s1_init.data(), N_strand, s2_init.data(), N_strand);
    double sgn_init = (L12_init >= 0.0) ? 1.0 : -1.0;

    #pragma omp parallel for schedule(dynamic)
    for (int g = 0; g < n_grid; ++g) {
        ClaspRng rng(base_seed + static_cast<uint64_t>(g) * 0xbf58476d1ce4e5b9ULL + 101ULL);
        double beta = betas[g];
        double gamma = gammas[g];
        Vec3 k_hat(std::cos(beta) * std::cos(gamma), std::sin(beta) * std::cos(gamma), std::sin(gamma));
        Vec3 e1, e2;
        build_photon_frame(k_hat, e1, e2);

        // Sector sign: cos(theta1)*cos(theta2) = (u1 . k_hat) * (u2 . k_hat)
        double sector_val = dot(u1, k_hat) * dot(u2, k_hat);

        int cnt_d = 0;
        int cnt_i = 0;
        int cnt_sec_d = 0;
        int cnt_sec_i = 0;
        int cnt_el = 0;

        for (int tr = 0; tr < n_trajs_per_dir; ++tr) {
            int h_gamma = (tr & 1) ? +1 : -1;
            double psi = rng.uniform(0.0, 2.0 * M_PI);
            double r_imp = (0.75 * R_gamma) * std::sqrt(rng.uniform01());
            double ang_imp = rng.uniform(0.0, 2.0 * M_PI);
            Vec3 b_perp = (e1 * std::cos(ang_imp) + e2 * std::sin(ang_imp)) * r_imp;

            double standoff = R_gamma + 2.0 * d;
            Vec3 loop_center = k_hat * standoff + b_perp;
            double tilt_x = rng.uniform(-0.2, 0.2);
            double tilt_y = rng.uniform(-0.2, 0.2);

            std::vector<Vec3> s1 = s1_init;
            std::vector<Vec3> s2 = s2_init;
            Vec3 loop_pts[20];
            int n_loop = 0;
            build_photon_clasp(loop_center, k_hat, R_gamma, d, h_gamma, psi, tilt_x, tilt_y, loop_pts, n_loop);

            double drift_step = (standoff + 1.5 * d) / static_cast<double>(n_steps);
            double rot_step = h_gamma * (1.5 * M_PI) / static_cast<double>(n_steps);
            double k_bend = 0.08;
            double signed_dL_best = 0.0;

            for (int step = 0; step < n_steps; ++step) {
                // 1. Advance photon loop along -k_hat with gentle advective drift + helical rotation
                Vec3 trial_center = loop_center
                    - k_hat * (drift_step * rng.uniform(0.6, 1.4))
                    + e1 * rng.uniform(-0.08 * d, 0.08 * d)
                    + e2 * rng.uniform(-0.08 * d, 0.08 * d);
                double trial_psi = psi + rot_step * rng.uniform(0.7, 1.3);
                Vec3 trial_loop[20];
                int n_trial = 0;
                build_photon_clasp(trial_center, k_hat, R_gamma, d, h_gamma, trial_psi, tilt_x, tilt_y, trial_loop, n_trial);

                bool overlap = false;
                double sp, tp;
                Vec3 c1, c2;
                for (int i = 0; i < n_trial - 1 && !overlap; ++i) {
                    for (int j = 0; j < N_strand - 1; ++j) {
                        if (segment_segment_closest_points(trial_loop[i], trial_loop[i + 1], s1[j], s1[j + 1], sp, tp, c1, c2) < d2) {
                            overlap = true; break;
                        }
                        if (segment_segment_closest_points(trial_loop[i], trial_loop[i + 1], s2[j], s2[j + 1], sp, tp, c1, c2) < d2) {
                            overlap = true; break;
                        }
                    }
                }
                if (!overlap) {
                    loop_center = trial_center;
                    psi = trial_psi;
                    for (int i = 0; i < n_trial; ++i) loop_pts[i] = trial_loop[i];
                    n_loop = n_trial;
                }

                // 2. Collective twist-transfer trial move when photon apex is within interaction range of crossing
                const Vec3& apex = loop_pts[2 + 6];
                double apex_r = norm(apex);
                if (apex_r < R_gamma + 2.5 * d) {
                    double dphi = h_gamma * rng.uniform(0.08, 0.22);
                    std::vector<Vec3> t1 = s1;
                    std::vector<Vec3> t2 = s2;
                    bool bonds_ok = true;
                    // Rigid half-strand twist around k_hat localized to the 4 central crossing beads
                    // so outer arms rotate rigidly (zero bond stretching) and twist propagates cleanly to boundary.
                    double dir1 = (dot(u1, k_hat) >= 0.0) ? 1.0 : -1.0;
                    double dir2 = (dot(u2, k_hat) >= 0.0) ? 1.0 : -1.0;
                    double mid_idx = 0.5 * (N_strand - 1);
                    for (int i = 0; i < N_strand; ++i) {
                        double w1 = 0.5 * (1.0 + std::tanh(dir1 * (i - mid_idx) / 1.5));
                        double w2 = 0.5 * (1.0 + std::tanh(dir2 * (i - mid_idx) / 1.5));
                        t1[i] = rotate_axis(s1[i], k_hat, dphi * w1);
                        t2[i] = rotate_axis(s2[i], k_hat, dphi * w2);
                    }
                    double b_min_dyn2 = (0.38 * d) * (0.38 * d);
                    double b_max_dyn2 = (0.68 * d) * (0.68 * d);
                    for (int i = 0; i < N_strand - 1 && bonds_ok; ++i) {
                        double l1 = norm2(t1[i + 1] - t1[i]);
                        double l2 = norm2(t2[i + 1] - t2[i]);
                        if (l1 < b_min_dyn2 || l1 > b_max_dyn2 || l2 < b_min_dyn2 || l2 > b_max_dyn2) bonds_ok = false;
                    }
                    if (bonds_ok) {
                        bool bad = false;
                        for (int i = 0; i < N_strand - 1 && !bad; ++i) {
                            for (int j = 0; j < N_strand - 1; ++j) {
                                if (segment_segment_closest_points(t1[i], t1[i + 1], t2[j], t2[j + 1], sp, tp, c1, c2) < d2) {
                                    bad = true; break;
                                }
                            }
                            for (int j = 0; j < n_loop - 1 && !bad; ++j) {
                                if (segment_segment_closest_points(t1[i], t1[i + 1], loop_pts[j], loop_pts[j + 1], sp, tp, c1, c2) < d2) {
                                    bad = true; break;
                                }
                                if (segment_segment_closest_points(t2[i], t2[i + 1], loop_pts[j], loop_pts[j + 1], sp, tp, c1, c2) < d2) {
                                    bad = true; break;
                                }
                            }
                        }
                        if (!bad) {
                            // Gentle bending energy cost in the core shear zone
                            double dE = 0.0;
                            auto bend = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
                                Vec3 v1 = b - a, v2 = c - b;
                                return k_bend * (1.0 - dot(v1, v2) / (norm(v1) * norm(v2) + 1e-15));
                            };
                            for (int i = 1; i < N_strand - 1; ++i) {
                                dE += bend(t1[i - 1], t1[i], t1[i + 1]) - bend(s1[i - 1], s1[i], s1[i + 1]);
                                dE += bend(t2[i - 1], t2[i], t2[i + 1]) - bend(s2[i - 1], s2[i], s2[i + 1]);
                            }
                            if (dE <= 0.0 || rng.uniform01() < std::exp(-dE)) {
                                s1.swap(t1);
                                s2.swap(t2);
                            }
                        }
                    }
                }

                // 3. Thermal hard-tube single-bead relaxation sweeps on s1 and s2
                for (int which = 0; which < 2; ++which) {
                    auto& cur = (which == 0) ? s1 : s2;
                    const auto& other = (which == 0) ? s2 : s1;

                    for (int m = 0; m < 6; ++m) {
                        int idx = 2 + static_cast<int>(rng.uniform01() * (N_strand - 4));
                        Vec3 old_p = cur[idx];
                        Vec3 new_p = old_p + Vec3(rng.uniform(-0.14 * d, 0.14 * d), rng.uniform(-0.14 * d, 0.14 * d), rng.uniform(-0.14 * d, 0.14 * d));
                        double l1 = norm2(new_p - cur[idx - 1]);
                        double l2 = norm2(cur[idx + 1] - new_p);
                        if (l1 < b_min2 || l1 > b_max2 || l2 < b_min2 || l2 > b_max2) continue;

                        auto bend = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
                            Vec3 v1 = b - a, v2 = c - b;
                            return k_bend * (1.0 - dot(v1, v2) / (norm(v1) * norm(v2) + 1e-15));
                        };
                        double dE = bend(cur[idx - 2], cur[idx - 1], new_p) - bend(cur[idx - 2], cur[idx - 1], old_p);
                        dE += bend(cur[idx - 1], new_p, cur[idx + 1]) - bend(cur[idx - 1], old_p, cur[idx + 1]);
                        dE += bend(new_p, cur[idx + 1], cur[idx + 2]) - bend(old_p, cur[idx + 1], cur[idx + 2]);
                        if (dE > 0.0 && rng.uniform01() >= std::exp(-dE)) continue;

                        bool bad = false;
                        for (int j = 0; j < N_strand - 1 && !bad; ++j) {
                            if (segment_segment_closest_points(cur[idx - 1], new_p, other[j], other[j + 1], sp, tp, c1, c2) < d2) bad = true;
                            if (!bad && segment_segment_closest_points(new_p, cur[idx + 1], other[j], other[j + 1], sp, tp, c1, c2) < d2) bad = true;
                            if (!bad && segment_triangle_intersect(other[j], other[j + 1], old_p, new_p, cur[idx - 1])) bad = true;
                            if (!bad && segment_triangle_intersect(other[j], other[j + 1], old_p, new_p, cur[idx + 1])) bad = true;
                        }
                        for (int j = 0; j < n_loop - 1 && !bad; ++j) {
                            if (segment_segment_closest_points(cur[idx - 1], new_p, loop_pts[j], loop_pts[j + 1], sp, tp, c1, c2) < d2) bad = true;
                            if (!bad && segment_segment_closest_points(new_p, cur[idx + 1], loop_pts[j], loop_pts[j + 1], sp, tp, c1, c2) < d2) bad = true;
                        }
                        if (!bad) cur[idx] = new_p;
                    }
                }

                // Periodically monitor Gauss linking integral
                if ((step + 1) % 8 == 0 || step == n_steps - 1) {
                    double L_now = calc_linking(s1.data(), N_strand, s2.data(), N_strand);
                    double dL_signed = (L_now - L12_init) * (-sgn_init); // >0 = untwist, <0 = over-twist
                    if (std::fabs(dL_signed) > std::fabs(signed_dL_best)) signed_dL_best = dL_signed;
                }
            }

            // Classify trajectory outcome based on achieved twist transfer threshold (|Delta L| >= 0.15)
            bool is_untwist = (signed_dL_best >= 0.15);
            bool is_overtwist = (signed_dL_best <= -0.15);
            if (is_untwist) {
                cnt_d++;
                if (sector_val >= 0.0) cnt_sec_d++;
                else cnt_sec_i++;
            } else if (is_overtwist) {
                cnt_i++;
                if (sector_val >= 0.0) cnt_sec_d++;
                else cnt_sec_i++;
            } else {
                cnt_el++;
            }
        }

        double inv_tr = 1.0 / static_cast<double>(n_trajs_per_dir);
        out_pd_dyn[g] = cnt_d * inv_tr;
        out_pi_dyn[g] = cnt_i * inv_tr;
        out_p_sector_d[g] = cnt_sec_d * inv_tr;
        out_p_sector_i[g] = cnt_sec_i * inv_tr;
        out_pelastic[g] = cnt_el * inv_tr;
    }
}

} // extern "C"
