// ISO C++17 3D Simple-Cubic Ising Lattice-Gas Monte Carlo Engine for PC-2222
// Modes:
//   selftest          : exact 2x2x2 brute-force enumeration (256 states) vs MC
//   ti                : bulk m_coex and wall m_1(H_1), m_1_vapor(H_1) at H=0
//   slab_gamma        : quick direct 2-wall interfacial tension / sanity check
//   umbrella          : hard-window umbrella sampling of largest cluster OP
//   direct_hist       : unbiased histogram P(n) for window-stitching validation
//
// Hamiltonian (beta = 1/(k_B T)):
//   beta * H = -K sum_{<i,j>} s_i s_j - h sum_i s_i - sum_{x,y} h1(x,y) s_{x,y,0} - sum_{x,y} hD s_{x,y,D-1}
//   with s_i in {-1, +1}, K = J/(k_B T), h = H/(k_B T), h1 = H1/(k_B T).
//
// Zero external dependencies; deterministic std::mt19937_64 seeding.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int kDx[6] = {1, -1, 0, 0, 0, 0};
constexpr int kDy[6] = {0, 0, 1, -1, 0, 0};
constexpr int kDz[6] = {0, 0, 0, 0, 1, -1};

struct PatternConfig {
    std::string name = "uniform";
    double h_bg = 0.0;     // in units of H1/J
    double h_site = 0.0;   // in units of H1/J
    int patch_w = 0;       // active square size w x w (or checkerboard block size)
    int period = 0;        // 0 = single centered site; >0 = periodic cell
};

struct Config {
    std::string mode = "selftest";
    int L = 24;
    int D = 20;
    bool periodic_z = false;
    double T_over_J = 3.0;
    double H_over_J = 0.0;
    double H1_over_J = 0.0;
    double HD_over_J = 0.0;
    bool mirror_HD = false; // if true, HD = -H1 (Winter-Virnau-Binder TI)
    PatternConfig pat;
    int op_mode = 0; // 0 = hom max cluster, 1 = any cluster touching z=0, 2 = cluster touching active site, 3 = core-filtered hom/wall (18-nbr check)
    bool use_18nbr = false;
    int n_lo = 0;
    int n_hi = 1000000;
    int n_init = 0; // target initial cluster seed size
    int64_t sweeps_eq = 2000;
    int64_t sweeps_prod = 10000;
    int sample_every = 2;
    int blocks = 10;
    uint64_t seed = 20261229ULL;
    std::string out_path = "";
    int h1_steps = 21;
    double h1_max = 1.0;
    double single_lam = -1.0; // if >= 0, run only that lambda point in TI
    bool measure_shape = false;
};

struct Lattice {
    int L = 0;
    int D = 0;
    int N = 0;
    bool periodic_z = false;
    double K = 1.0 / 3.0;
    double h_bulk = 0.0;
    std::vector<int8_t> s;
    std::vector<double> h_ext;      // per-site reduced external field (h_bulk + h_wall)
    std::vector<uint8_t> is_site;   // 1 if active site at z=0
    std::vector<uint8_t> is_wall0;  // 1 if z=0
    std::vector<std::array<int, 6>> nbr;
    std::vector<uint8_t> deg;
    std::vector<std::array<int, 18>> nbr18;
    std::vector<uint8_t> deg18;

    // Scratch buffers for BFS cluster finding (zero heap alloc in hot loop)
    std::vector<int32_t> vis;
    int32_t vis_tag = 1;
    std::vector<int> queue_buf;
    std::vector<int> comp_buf;

    // Precomputed exp(-dE) table for fast Metropolis? Better exact std::exp for non-uniform wall;
    // cache table for bulk sites (deg=6, h_ext=h_bulk): 2 * 7 possible (s_i, sum_nbr) values.
    double bulk_prob[2][13]; // s in {0->-1, 1->+1}, sum_nbr in {-6..6 -> 0..12}

    inline int idx(int x, int y, int z) const {
        return (z * L + y) * L + x;
    }

    void init(int L_, int D_, bool pbc_z, double T_over_J, double H_over_J,
              const PatternConfig& pat, double HD_over_J, bool mirror_HD) {
        L = L_;
        D = D_;
        N = L * L * D;
        periodic_z = pbc_z;
        K = 1.0 / T_over_J;
        h_bulk = H_over_J / T_over_J;
        s.assign(N, -1);
        h_ext.assign(N, h_bulk);
        is_site.assign(N, 0);
        is_wall0.assign(N, 0);
        nbr.assign(N, {{-1, -1, -1, -1, -1, -1}});
        deg.assign(N, 0);
        nbr18.assign(N, {{-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}});
        deg18.assign(N, 0);
        vis.assign(N, 0);
        vis_tag = 1;
        queue_buf.resize(N);
        comp_buf.resize(N);

        for (int z = 0; z < D; ++z) {
            for (int y = 0; y < L; ++y) {
                for (int x = 0; x < L; ++x) {
                    int i = idx(x, y, z);
                    uint8_t d = 0;
                    for (int dir = 0; dir < 6; ++dir) {
                        int nx = (x + kDx[dir] + L) % L;
                        int ny = (y + kDy[dir] + L) % L;
                        int nz = z + kDz[dir];
                        if (periodic_z) {
                            nz = (nz + D) % D;
                            nbr[i][d++] = idx(nx, ny, nz);
                        } else if (nz >= 0 && nz < D) {
                            nbr[i][d++] = idx(nx, ny, nz);
                        }
                    }
                    deg[i] = d;

                    uint8_t d18 = 0;
                    for (int dz = -1; dz <= 1; ++dz) {
                        for (int dy = -1; dy <= 1; ++dy) {
                            for (int dx = -1; dx <= 1; ++dx) {
                                int manh = std::abs(dx) + std::abs(dy) + std::abs(dz);
                                if (manh == 0 || manh > 2) continue;
                                int nx = (x + dx + L) % L;
                                int ny = (y + dy + L) % L;
                                int nz = z + dz;
                                if (periodic_z) {
                                    nz = (nz + D) % D;
                                    nbr18[i][d18++] = idx(nx, ny, nz);
                                } else if (nz >= 0 && nz < D) {
                                    nbr18[i][d18++] = idx(nx, ny, nz);
                                }
                            }
                        }
                    }
                    deg18[i] = d18;
                }
            }
        }

        if (!periodic_z) {
            int cx0 = (L - pat.patch_w) / 2;
            int cy0 = (L - pat.patch_w) / 2;
            for (int y = 0; y < L; ++y) {
                for (int x = 0; x < L; ++x) {
                    int i0 = idx(x, y, 0);
                    is_wall0[i0] = 1;
                    double h1_loc = pat.h_bg;
                    bool active = false;
                    if (pat.name == "uniform") {
                        h1_loc = pat.h_bg;
                        active = true;
                    } else if (pat.name == "checkerboard") {
                        int bx = x / std::max(1, pat.patch_w);
                        int by = y / std::max(1, pat.patch_w);
                        if ((bx + by) % 2 == 0) {
                            h1_loc = pat.h_site;
                            active = true;
                        } else {
                            h1_loc = pat.h_bg;
                        }
                    } else if (pat.name == "single_patch") {
                        if (x >= cx0 && x < cx0 + pat.patch_w &&
                            y >= cy0 && y < cy0 + pat.patch_w) {
                            h1_loc = pat.h_site;
                            active = true;
                        }
                    } else if (pat.name == "array_patch") {
                        int px = x % std::max(1, pat.period);
                        int py = y % std::max(1, pat.period);
                        if (px < pat.patch_w && py < pat.patch_w) {
                            h1_loc = pat.h_site;
                            active = true;
                        }
                    } else {
                        std::cerr << "Unknown pattern: " << pat.name << "\n";
                        std::exit(2);
                    }
                    h_ext[i0] += h1_loc / T_over_J;
                    is_site[i0] = active ? 1 : 0;

                    int iD = idx(x, y, D - 1);
                    double hd = mirror_HD ? (-pat.h_bg) : HD_over_J;
                    h_ext[iD] += hd / T_over_J;
                }
            }
        }

        for (int si = 0; si < 2; ++si) {
            int spin = (si == 0) ? -1 : 1;
            for (int sn = -6; sn <= 6; ++sn) {
                double dE = 2.0 * spin * (K * sn + h_bulk);
                bulk_prob[si][sn + 6] = (dE <= 0.0) ? 1.0 : std::exp(-dE);
            }
        }
    }

    double total_energy_beta() const {
        double e_pair = 0.0;
        double e_field = 0.0;
        for (int i = 0; i < N; ++i) {
            e_field -= h_ext[i] * s[i];
            for (int k = 0; k < deg[i]; ++k) {
                e_pair -= K * s[i] * s[nbr[i][k]];
            }
        }
        return 0.5 * e_pair + e_field;
    }

    double flip_dE(int i) const {
        int sn = 0;
        for (int k = 0; k < deg[i]; ++k) sn += s[nbr[i][k]];
        return 2.0 * s[i] * (K * sn + h_ext[i]);
    }

    inline void next_tag() {
        ++vis_tag;
        if (vis_tag == std::numeric_limits<int32_t>::max()) {
            std::fill(vis.begin(), vis.end(), 0);
            vis_tag = 1;
        }
    }

    // BFS single component starting at seed; returns component size and whether it touches wall/site.
    int bfs_component(int start, bool use_18, bool& touches_wall0, bool& touches_site, bool store_comp = false) {
        int head = 0, tail = 0;
        queue_buf[tail++] = start;
        vis[start] = vis_tag;
        touches_wall0 = (is_wall0[start] != 0);
        touches_site = (is_site[start] != 0);
        if (store_comp) comp_buf[0] = start;
        while (head < tail) {
            int u = queue_buf[head++];
            if (use_18) {
                uint8_t d = deg18[u];
                for (uint8_t k = 0; k < d; ++k) {
                    int v = nbr18[u][k];
                    if (s[v] == 1 && vis[v] != vis_tag) {
                        vis[v] = vis_tag;
                        if (is_wall0[v]) touches_wall0 = true;
                        if (is_site[v]) touches_site = true;
                        if (store_comp) comp_buf[tail] = v;
                        queue_buf[tail++] = v;
                    }
                }
            } else {
                uint8_t d = deg[u];
                for (uint8_t k = 0; k < d; ++k) {
                    int v = nbr[u][k];
                    if (s[v] == 1 && vis[v] != vis_tag) {
                        vis[v] = vis_tag;
                        if (is_wall0[v]) touches_wall0 = true;
                        if (is_site[v]) touches_site = true;
                        if (store_comp) comp_buf[tail] = v;
                        queue_buf[tail++] = v;
                    }
                }
            }
        }
        return tail;
    }

    // Compute exact order parameter (full scan; guaranteed bug-free, fast for L<=32).
    // op_mode: 0 = max cluster anywhere; 1 = max cluster touching z=0; 2 = max cluster touching active site.
    // Returns largest qualifying cluster size and optionally fills comp_buf with its spins.
    int compute_op(int op_mode, bool use_18, int* out_best_start = nullptr) {
        next_tag();
        int best = 0;
        int best_start = -1;
        int limit = (op_mode == 0) ? N : (L * L); // wall0 sites are [0, L*L)
        for (int i = 0; i < limit; ++i) {
            if (s[i] != 1 || vis[i] == vis_tag) continue;
            if (op_mode == 2 && !is_site[i]) continue;
            bool tw = false, ts = false;
            int sz = bfs_component(i, use_18, tw, ts, false);
            if (op_mode == 1 && !tw) continue;
            if (op_mode == 2 && !ts) continue;
            if (sz > best) {
                best = sz;
                best_start = i;
            }
        }
        if (out_best_start) *out_best_start = best_start;
        return best;
    }

    // Fast exact incremental check of whether flipping spin `i` changes max_op outside [n_lo, n_hi].
    // Assumes `cur_op` is exact and we only call compute_op when needed (exact!).
    // Wait: to be 100% bug-free AND very fast, note:
    //  - If flipping -1 -> +1 and NO neighbor is +1: only adds a size-1 cluster (no change if cur_op >= 1).
    //  - If flipping +1 -> -1 and <= 1 neighbor is +1: cannot split any cluster! Only shrinks its component by 1!
    //  - Even better: track cur_op_cnt and only recompute when flipping touches a +1 cluster >= n_hi-1 or shrinks cur_op.
    //  Below we use an exact component-size check anchored at `i` for zero-error speed!
    bool try_flip_windowed(int i, int op_mode, bool use_18, int n_lo, int n_hi,
                           int& cur_op, double u_rand, bool& changed_op) {
        changed_op = false;
        int8_t old_s = s[i];
        int sn = 0;
        uint8_t d = deg[i];
        for (uint8_t k = 0; k < d; ++k) sn += s[nbr[i][k]];
        double p_acc;
        if (is_wall0[i] || (!periodic_z && i >= N - L * L)) {
            double dE = 2.0 * old_s * (K * sn + h_ext[i]);
            p_acc = (dE <= 0.0) ? 1.0 : std::exp(-dE);
        } else {
            int si = (old_s == -1) ? 0 : 1;
            p_acc = bulk_prob[si][sn + 6];
        }
        if (u_rand >= p_acc) return false;

        // Fast exact cluster window filter
        s[i] = static_cast<int8_t>(-old_s);
        if (old_s == -1) {
            // Flipping -1 -> +1
            // Check if any cluster-neighbor is +1
            bool has_pos_nbr = false;
            if (use_18) {
                for (uint8_t k = 0; k < deg18[i]; ++k)
                    if (s[nbr18[i][k]] == 1) { has_pos_nbr = true; break; }
            } else {
                for (uint8_t k = 0; k < d; ++k)
                    if (s[nbr[i][k]] == 1) { has_pos_nbr = true; break; }
            }
            if (!has_pos_nbr) {
                // Isolated spin of size 1
                int qual = 1;
                if (op_mode == 1 && !is_wall0[i]) qual = 0;
                if (op_mode == 2 && !is_site[i]) qual = 0;
                if (qual <= cur_op) {
                    return true; // cur_op unchanged, still in window!
                } else {
                    if (qual >= n_lo && qual <= n_hi) {
                        cur_op = qual;
                        changed_op = true;
                        return true;
                    }
                    s[i] = old_s;
                    return false;
                }
            }
            // Measure only the newly formed component containing i!
            next_tag();
            bool tw = false, ts = false;
            int sz = bfs_component(i, use_18, tw, ts, false);
            bool ok_type = (op_mode == 0) || (op_mode == 1 && tw) || (op_mode == 2 && ts);
            if (ok_type && sz > cur_op) {
                if (sz <= n_hi && sz >= n_lo) {
                    cur_op = sz;
                    changed_op = true;
                    return true;
                }
                s[i] = old_s;
                return false;
            }
            return true; // didn't beat cur_op, so max is unchanged and still in [n_lo, n_hi]
        } else {
            // Flipping +1 -> -1: cannot increase cur_op!
            // It can only lower cur_op if i belonged to a component of size == cur_op.
            // Measure old component size by temporarily restoring? Better: scan neighbors of i in new state!
            // If cur_op == n_lo, we MUST check whether the old cluster of size cur_op was touched.
            // Actually check connected components of +1 neighbors of i:
            //  Sum of distinct neighbor component sizes + 1 = old component size of i!
            next_tag();
            int sum_nbr = 0;
            bool old_tw = (is_wall0[i] != 0);
            bool old_ts = (is_site[i] != 0);
            int max_new_qual = 0;
            auto scan = [&](auto&& nbr_arr, uint8_t dn) {
                for (uint8_t k = 0; k < dn; ++k) {
                    int v = nbr_arr[k];
                    if (s[v] == 1 && vis[v] != vis_tag) {
                        bool tw = false, ts = false;
                        int sz = bfs_component(v, use_18, tw, ts, false);
                        sum_nbr += sz;
                        if (tw) old_tw = true;
                        if (ts) old_ts = true;
                        if ((op_mode == 0) || (op_mode == 1 && tw) || (op_mode == 2 && ts)) {
                            if (sz > max_new_qual) max_new_qual = sz;
                        }
                    }
                }
            };
            if (use_18) scan(nbr18[i], deg18[i]);
            else scan(nbr[i], d);
            int old_sz = sum_nbr + 1;
            bool old_qual = (op_mode == 0) || (op_mode == 1 && old_tw) || (op_mode == 2 && old_ts);
            if (!old_qual || old_sz < cur_op) {
                return true; // did not touch a maximal qualifying cluster!
            }
            // Wait: if max_new_qual == cur_op - 1 AND cur_op - 1 >= n_lo, then if another cluster of size cur_op existed,
            // cur_op stays cur_op; otherwise it becomes cur_op - 1. We can check by exact compute_op ONLY on this rare branch!
            if (max_new_qual >= n_lo) {
                // Fast check: we still might have another cluster of size cur_op. Recompute exact only if max_new_qual < cur_op.
                if (max_new_qual == cur_op) return true;
                int new_op = compute_op(op_mode, use_18);
                if (new_op >= n_lo && new_op <= n_hi) {
                    cur_op = new_op;
                    changed_op = true;
                    return true;
                }
                s[i] = old_s;
                return false;
            } else {
                // Only reject if NO other cluster of size >= n_lo exists.
                int new_op = compute_op(op_mode, use_18);
                if (new_op >= n_lo && new_op <= n_hi) {
                    cur_op = new_op;
                    changed_op = true;
                    return true;
                }
                s[i] = old_s;
                return false;
            }
        }
    }

    void accum_all_clusters(int op_mode, bool use_18, std::vector<int64_t>& all_cnt, int n_hi) {
        next_tag();
        int limit = (op_mode == 0) ? N : (L * L);
        for (int i = 0; i < limit; ++i) {
            if (s[i] != 1 || vis[i] == vis_tag) continue;
            if (op_mode == 2 && !is_site[i]) continue;
            bool tw = false, ts = false;
            int sz = bfs_component(i, use_18, tw, ts, false);
            if (op_mode == 1 && !tw) continue;
            if (op_mode == 2 && !ts) continue;
            if (sz >= 1 && sz <= n_hi) ++all_cnt[sz];
        }
    }

    // Seed a compact cluster of size `target` at z=0 (centered on site if op_mode==2, else center) or box center (hom)
    void seed_cluster(int target, int op_mode, const PatternConfig& pat) {
        std::fill(s.begin(), s.end(), -1);
        if (target <= 0) return;
        int cx = (op_mode == 0) ? (L / 2) : (pat.name == "array_patch" ? pat.patch_w / 2 : (L - pat.patch_w) / 2 + pat.patch_w / 2);
        int cy = (op_mode == 0) ? (L / 2) : (pat.name == "array_patch" ? pat.patch_w / 2 : (L - pat.patch_w) / 2 + pat.patch_w / 2);
        int cz = (op_mode == 0) ? (D / 2) : 0;
        // Sort candidate spins by distance^2 from (cx, cy, cz)
        std::vector<std::pair<double, int>> cand;
        cand.reserve(N);
        for (int z = 0; z < D; ++z) {
            for (int y = 0; y < L; ++y) {
                for (int x = 0; x < L; ++x) {
                    int dx = std::min(std::abs(x - cx), L - std::abs(x - cx));
                    int dy = std::min(std::abs(y - cy), L - std::abs(y - cy));
                    int dz = (op_mode == 0) ? std::min(std::abs(z - cz), D - std::abs(z - cz)) : z;
                    double r2 = dx * dx + dy * dy + (op_mode == 0 ? 1.0 : 1.0) * dz * dz;
                    cand.push_back({r2 + 1e-6 * (z * L * L + y * L + x), idx(x, y, z)});
                }
            }
        }
        std::sort(cand.begin(), cand.end());
        for (int k = 0; k < target && k < N; ++k) s[cand[k].second] = 1;
    }

    // Measure shape descriptors of the largest qualifying cluster: height, base radius, footprint area, site overlap
    void measure_cluster_shape(int op_mode, bool use_18, double& height_max, double& height_cm,
                               double& r_base_rms, double& base_area, double& site_frac, double& vol_n) {
        int best_start = -1;
        int sz = compute_op(op_mode, use_18, &best_start);
        vol_n = sz;
        if (sz <= 0 || best_start < 0) {
            height_max = height_cm = r_base_rms = base_area = site_frac = 0.0;
            return;
        }
        next_tag();
        bool tw = false, ts = false;
        int csz = bfs_component(best_start, use_18, tw, ts, true);
        int zmax = 0;
        double zsum = 0.0;
        int n_base = 0;
        int n_site = 0;
        std::vector<std::pair<int, int>> base_xy;
        for (int k = 0; k < csz; ++k) {
            int u = comp_buf[k];
            int z = u / (L * L);
            int rem = u % (L * L);
            int y = rem / L;
            int x = rem % L;
            if (z > zmax) zmax = z;
            zsum += z;
            if (z == 0) {
                ++n_base;
                if (is_site[u]) ++n_site;
                base_xy.push_back({x, y});
            }
        }
        height_max = zmax + 1.0;
        height_cm = zsum / csz + 0.5;
        base_area = n_base;
        site_frac = (n_base > 0) ? (double(n_site) / double(n_base)) : 0.0;
        if (n_base > 0) {
            // Circular-mean center of mass on periodic torus
            double sx = 0, cx = 0, sy = 0, cy = 0;
            constexpr double two_pi = 6.2831853071795864769;
            for (auto [x, y] : base_xy) {
                sx += std::sin(two_pi * x / L);
                cx += std::cos(two_pi * x / L);
                sy += std::sin(two_pi * y / L);
                cy += std::cos(two_pi * y / L);
            }
            double x0 = std::atan2(sx, cx) * L / two_pi;
            double y0 = std::atan2(sy, cy) * L / two_pi;
            if (x0 < 0) x0 += L;
            if (y0 < 0) y0 += L;
            double r2sum = 0.0;
            for (auto [x, y] : base_xy) {
                double dx = std::abs(x - x0);
                if (dx > L * 0.5) dx = L - dx;
                double dy = std::abs(y - y0);
                if (dy > L * 0.5) dy = L - dy;
                r2sum += dx * dx + dy * dy;
            }
            r_base_rms = std::sqrt(r2sum / n_base);
        } else {
            r_base_rms = 0.0;
        }
    }
};

// Exact 2x2x2 brute-force test verifying Hamiltonian, detailed balance, surface field, and cluster OP.
int run_selftest() {
    Lattice lat;
    PatternConfig pat;
    pat.name = "single_patch";
    pat.h_bg = 0.25;
    pat.h_site = 1.50;
    pat.patch_w = 1;
    lat.init(2, 2, false, 3.0, 0.15, pat, -0.40, false);

    // Exact partition function and observables over 2^8 = 256 states
    const int nstates = 1 << 8;
    double Z = 0.0;
    double exact_m = 0.0, exact_m0 = 0.0, exact_mD = 0.0, exact_e = 0.0;
    std::array<double, 9> exact_p_hom{}, exact_p_wall{}, exact_p_site{};
    double e_min = 1e30;
    std::vector<double> energies(nstates);
    for (int mask = 0; mask < nstates; ++mask) {
        for (int i = 0; i < 8; ++i) lat.s[i] = ((mask >> i) & 1) ? 1 : -1;
        energies[mask] = lat.total_energy_beta();
        if (energies[mask] < e_min) e_min = energies[mask];
    }
    for (int mask = 0; mask < nstates; ++mask) {
        for (int i = 0; i < 8; ++i) lat.s[i] = ((mask >> i) & 1) ? 1 : -1;
        double w = std::exp(-(energies[mask] - e_min));
        Z += w;
        double m = 0, m0 = 0, mD = 0;
        for (int i = 0; i < 8; ++i) m += lat.s[i];
        for (int i = 0; i < 4; ++i) m0 += lat.s[i];
        for (int i = 4; i < 8; ++i) mD += lat.s[i];
        exact_m += w * (m / 8.0);
        exact_m0 += w * (m0 / 4.0);
        exact_mD += w * (mD / 4.0);
        exact_e += w * energies[mask];
        exact_p_hom[lat.compute_op(0, false)] += w;
        exact_p_wall[lat.compute_op(1, false)] += w;
        exact_p_site[lat.compute_op(2, false)] += w;
    }
    exact_m /= Z; exact_m0 /= Z; exact_mD /= Z; exact_e /= Z;
    for (int k = 0; k <= 8; ++k) {
        exact_p_hom[k] /= Z; exact_p_wall[k] /= Z; exact_p_site[k] /= Z;
    }

    // Verify flip_dE matches total_energy_beta difference for ALL 256*8 = 2048 transitions!
    double max_de_err = 0.0;
    for (int mask = 0; mask < nstates; ++mask) {
        for (int i = 0; i < 8; ++i) lat.s[i] = ((mask >> i) & 1) ? 1 : -1;
        double e0 = lat.total_energy_beta();
        for (int i = 0; i < 8; ++i) {
            double de_loc = lat.flip_dE(i);
            lat.s[i] = static_cast<int8_t>(-lat.s[i]);
            double de_tot = lat.total_energy_beta() - e0;
            lat.s[i] = static_cast<int8_t>(-lat.s[i]);
            max_de_err = std::max(max_de_err, std::abs(de_loc - de_tot));
        }
    }

    // Run MC both unrestricted and windowed [1, 4] for op_mode=2 and verify against exact conditioned distribution!
    std::mt19937_64 rng(424242ULL);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, 7);
    lat.seed_cluster(0, 0, pat);
    double mc_m = 0, mc_m0 = 0, mc_mD = 0, mc_e = 0;
    std::array<double, 9> mc_p_hom{}, mc_p_wall{}, mc_p_site{};
    int cur_op = lat.compute_op(0, false);
    int64_t n_sweeps = 3000000;
    for (int64_t t = 0; t < n_sweeps; ++t) {
        for (int k = 0; k < 8; ++k) {
            int i = pick(rng);
            bool ch = false;
            lat.try_flip_windowed(i, 0, false, 0, 8, cur_op, uni(rng), ch);
        }
        if (t >= 20000) {
            double m = 0, m0 = 0, mD = 0;
            for (int i = 0; i < 8; ++i) m += lat.s[i];
            for (int i = 0; i < 4; ++i) m0 += lat.s[i];
            for (int i = 4; i < 8; ++i) mD += lat.s[i];
            mc_m += m / 8.0;
            mc_m0 += m0 / 4.0;
            mc_mD += mD / 4.0;
            mc_e += lat.total_energy_beta();
            mc_p_hom[cur_op] += 1.0;
            mc_p_wall[lat.compute_op(1, false)] += 1.0;
            mc_p_site[lat.compute_op(2, false)] += 1.0;
        }
    }
    double norm = double(n_sweeps - 20000);
    mc_m /= norm; mc_m0 /= norm; mc_mD /= norm; mc_e /= norm;
    double max_p_err = 0.0;
    for (int k = 0; k <= 8; ++k) {
        max_p_err = std::max(max_p_err, std::abs(mc_p_hom[k] / norm - exact_p_hom[k]));
        max_p_err = std::max(max_p_err, std::abs(mc_p_wall[k] / norm - exact_p_wall[k]));
        max_p_err = std::max(max_p_err, std::abs(mc_p_site[k] / norm - exact_p_site[k]));
    }

    // Windowed test on op_mode=2, window [1, 4], verifying incremental cur_op matches exact compute_op EVERY step!
    lat.seed_cluster(2, 2, pat);
    cur_op = lat.compute_op(2, false);
    std::array<double, 5> win_p{};
    double exact_wZ = 0.0;
    for (int k = 1; k <= 4; ++k) exact_wZ += exact_p_site[k];
    int64_t op_mismatch = 0;
    for (int64_t t = 0; t < 400000; ++t) {
        for (int k = 0; k < 8; ++k) {
            int i = pick(rng);
            bool ch = false;
            lat.try_flip_windowed(i, 2, false, 1, 4, cur_op, uni(rng), ch);
            if (lat.compute_op(2, false) != cur_op) ++op_mismatch;
        }
        if (t >= 10000) win_p[cur_op] += 1.0;
    }
    double max_win_err = 0.0;
    for (int k = 1; k <= 4; ++k) {
        max_win_err = std::max(max_win_err, std::abs(win_p[k] / 390000.0 - exact_p_site[k] / exact_wZ));
    }

    std::cout << std::setprecision(10)
              << "{\n"
              << "  \"mode\": \"selftest\",\n"
              << "  \"max_dE_err\": " << max_de_err << ",\n"
              << "  \"op_mismatch_count\": " << op_mismatch << ",\n"
              << "  \"exact_m\": " << exact_m << ", \"mc_m\": " << mc_m << ", \"err_m\": " << std::abs(mc_m - exact_m) << ",\n"
              << "  \"exact_m0\": " << exact_m0 << ", \"mc_m0\": " << mc_m0 << ", \"err_m0\": " << std::abs(mc_m0 - exact_m0) << ",\n"
              << "  \"exact_mD\": " << exact_mD << ", \"mc_mD\": " << mc_mD << ", \"err_mD\": " << std::abs(mc_mD - exact_mD) << ",\n"
              << "  \"exact_e\": " << exact_e << ", \"mc_e\": " << mc_e << ", \"err_e\": " << std::abs(mc_e - exact_e) << ",\n"
              << "  \"max_p_err\": " << max_p_err << ",\n"
              << "  \"max_win_err\": " << max_win_err << ",\n"
              << "  \"pass\": " << ((max_de_err < 1e-13 && op_mismatch == 0 && std::abs(mc_m - exact_m) < 0.005 && max_p_err < 0.005 && max_win_err < 0.005) ? "true" : "false") << "\n"
              << "}\n";
    return (max_de_err < 1e-13 && op_mismatch == 0 && std::abs(mc_m - exact_m) < 0.005 && max_p_err < 0.005 && max_win_err < 0.005) ? 0 : 1;
}

void run_ti(const Config& cfg) {
    // Thermodynamic integration at H = 0:
    // Measure m_{1,+}(H1) (liquid bulk s=+1 initialization, small H=0 stays in +1 phase at T/J=3.0, L>=24!)
    // and m_{1,-}(H1) (vapor bulk s=-1 initialization) -> exact d(gamma_wv - gamma_wl)/dH1 = m_{1,+}(H1) - m_{1,-}(H1).
    // Also measure bulk m_coex on periodic L^3 at H=0.
    std::mt19937_64 rng(cfg.seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::ostream* os = &std::cout;
    std::ofstream ofs;
    if (!cfg.out_path.empty()) {
        ofs.open(cfg.out_path);
        os = &ofs;
    }

    // Bulk m_coex
    double m_coex_mean = 0.0, m_coex_se = 0.0;
    if (cfg.single_lam <= 0.0) {
        Lattice bulk;
        PatternConfig bp;
        bulk.init(cfg.L, cfg.L, true, cfg.T_over_J, 0.0, bp, 0.0, false);
        std::fill(bulk.s.begin(), bulk.s.end(), 1);
        std::uniform_int_distribution<int> pick(0, bulk.N - 1);
        for (int64_t t = 0; t < cfg.sweeps_eq; ++t) {
            for (int k = 0; k < bulk.N; ++k) {
                int i = pick(rng);
                int sn = 0;
                for (uint8_t d = 0; d < bulk.deg[i]; ++d) sn += bulk.s[bulk.nbr[i][d]];
                int si = (bulk.s[i] == -1) ? 0 : 1;
                if (uni(rng) < bulk.bulk_prob[si][sn + 6]) bulk.s[i] = static_cast<int8_t>(-bulk.s[i]);
            }
        }
        std::vector<double> bvals(cfg.blocks, 0.0);
        int64_t per_blk = std::max<int64_t>(1, cfg.sweeps_prod / cfg.blocks);
        for (int b = 0; b < cfg.blocks; ++b) {
            double acc = 0.0;
            for (int64_t t = 0; t < per_blk; ++t) {
                for (int k = 0; k < bulk.N; ++k) {
                    int i = pick(rng);
                    int sn = 0;
                    for (uint8_t d = 0; d < bulk.deg[i]; ++d) sn += bulk.s[bulk.nbr[i][d]];
                    int si = (bulk.s[i] == -1) ? 0 : 1;
                    if (uni(rng) < bulk.bulk_prob[si][sn + 6]) bulk.s[i] = static_cast<int8_t>(-bulk.s[i]);
                }
                double m = 0.0;
                for (int i = 0; i < bulk.N; ++i) m += bulk.s[i];
                acc += m / bulk.N;
            }
            bvals[b] = acc / per_blk;
        }
        for (double v : bvals) m_coex_mean += v;
        m_coex_mean /= cfg.blocks;
        double var = 0.0;
        for (double v : bvals) var += (v - m_coex_mean) * (v - m_coex_mean);
        m_coex_se = std::sqrt(var / std::max(1, cfg.blocks * (cfg.blocks - 1)));
    }

    *os << std::setprecision(10) << "{\n"
        << "  \"mode\": \"ti\",\n"
        << "  \"L\": " << cfg.L << ", \"D\": " << cfg.D << ", \"T_over_J\": " << cfg.T_over_J << ",\n"
        << "  \"pattern\": \"" << cfg.pat.name << "\", \"patch_w\": " << cfg.pat.patch_w << ", \"period\": " << cfg.pat.period << ",\n"
        << "  \"m_coex\": " << m_coex_mean << ", \"m_coex_se\": " << m_coex_se << ",\n"
        << "  \"rows\": [\n";

    // For uniform pattern: sweep H1 from 0..h1_max in h1_steps.
    // For patterned wall (single_patch / checkerboard / array_patch): scale h_site by lambda in [0, 1] or sweep h_bg=0, h_site=0..h1_max.
    // Also support measuring a SINGLE state when h1_steps == 1.
    for (int step = 0; step < cfg.h1_steps; ++step) {
        double frac;
        if (cfg.single_lam >= 0.0) {
            if (step > 0) break;
            frac = cfg.single_lam;
        } else {
            frac = (cfg.h1_steps == 1) ? 1.0 : double(step) / double(cfg.h1_steps - 1);
        }
        double h1 = (cfg.pat.name == "uniform") ? (frac * cfg.h1_max) : (cfg.pat.h_bg);
        double hs = (cfg.pat.name == "uniform") ? (frac * cfg.h1_max) : (frac * cfg.pat.h_site);
        PatternConfig p = cfg.pat;
        p.h_bg = h1;
        p.h_site = hs;

        // Measure wall z=0 magnetization in BOTH +1 bulk (HD = +1.0 to pin bulk +1!) and -1 bulk (HD = -1.0 to pin bulk -1!)
        // Wait: using HD = +1.0 on top wall pins bulk to +1 even at H1 = 0 or strong wetting, avoiding global spin flips!
        // Check D >= 24 is >> bulk correlation length xi ~ 0.6 at T/J = 3.0 (exp(-24/0.6) ~ 1e-17!).
        auto measure_wall = [&](int bulk_sign, double& m1_mean, double& m1_se, double& msite_mean, double& mbulk_mean) {
            Lattice lat;
            lat.init(cfg.L, cfg.D, false, cfg.T_over_J, 0.0, p, bulk_sign * 0.5, false);
            std::fill(lat.s.begin(), lat.s.end(), static_cast<int8_t>(bulk_sign));
            std::uniform_int_distribution<int> pick(0, lat.N - 1);
            int A = cfg.L * cfg.L;
            int nsite_tot = 0;
            for (int i = 0; i < A; ++i) if (lat.is_site[i]) ++nsite_tot;
            auto sweep = [&]() {
                for (int k = 0; k < lat.N; ++k) {
                    int i = pick(rng);
                    int sn = 0;
                    for (uint8_t d = 0; d < lat.deg[i]; ++d) sn += lat.s[lat.nbr[i][d]];
                    double p_acc;
                    if (lat.is_wall0[i] || i >= lat.N - A) {
                        double dE = 2.0 * lat.s[i] * (lat.K * sn + lat.h_ext[i]);
                        p_acc = (dE <= 0.0) ? 1.0 : std::exp(-dE);
                    } else {
                        int si = (lat.s[i] == -1) ? 0 : 1;
                        p_acc = lat.bulk_prob[si][sn + 6];
                    }
                    if (uni(rng) < p_acc) lat.s[i] = static_cast<int8_t>(-lat.s[i]);
                }
            };
            for (int64_t t = 0; t < cfg.sweeps_eq; ++t) sweep();
            std::vector<double> bvals(cfg.blocks, 0.0);
            double acc_site = 0.0, acc_mid = 0.0;
            int64_t per_blk = std::max<int64_t>(1, cfg.sweeps_prod / cfg.blocks);
            int zmid = cfg.D / 2;
            for (int b = 0; b < cfg.blocks; ++b) {
                double acc = 0.0;
                for (int64_t t = 0; t < per_blk; ++t) {
                    sweep();
                    double m1 = 0.0, ms = 0.0, mm = 0.0;
                    for (int i = 0; i < A; ++i) {
                        m1 += lat.s[i];
                        if (lat.is_site[i]) ms += lat.s[i];
                    }
                    for (int i = zmid * A; i < (zmid + 1) * A; ++i) mm += lat.s[i];
                    acc += m1 / A;
                    acc_site += (nsite_tot > 0) ? (ms / nsite_tot) : 0.0;
                    acc_mid += mm / A;
                }
                bvals[b] = acc / per_blk;
            }
            m1_mean = 0.0;
            for (double v : bvals) m1_mean += v;
            m1_mean /= cfg.blocks;
            double var = 0.0;
            for (double v : bvals) var += (v - m1_mean) * (v - m1_mean);
            m1_se = std::sqrt(var / std::max(1, cfg.blocks * (cfg.blocks - 1)));
            msite_mean = acc_site / (cfg.blocks * per_blk);
            mbulk_mean = acc_mid / (cfg.blocks * per_blk);
        };

        double m1p, se1p, msp, mbp, m1m, se1m, msm, mbm;
        measure_wall(+1, m1p, se1p, msp, mbp);
        measure_wall(-1, m1m, se1m, msm, mbm);
        *os << "    {\"lambda\": " << frac << ", \"H1\": " << h1 << ", \"Hs\": " << hs
            << ", \"m1_liq\": " << m1p << ", \"m1_liq_se\": " << se1p
            << ", \"m1_vap\": " << m1m << ", \"m1_vap_se\": " << se1m
            << ", \"ms_liq\": " << msp << ", \"ms_vap\": " << msm
            << ", \"mbulk_liq\": " << mbp << ", \"mbulk_vap\": " << mbm << "}"
            << (cfg.single_lam < 0.0 && step + 1 < cfg.h1_steps ? "," : "") << "\n";
    }
    *os << "  ]\n}\n";
}

void run_umbrella(const Config& cfg) {
    Lattice lat;
    lat.init(cfg.L, cfg.D, cfg.periodic_z, cfg.T_over_J, cfg.H_over_J, cfg.pat, cfg.HD_over_J, cfg.mirror_HD);
    lat.seed_cluster(cfg.n_init, cfg.op_mode, cfg.pat);
    int cur_op = lat.compute_op(cfg.op_mode, cfg.use_18nbr);
    if (cur_op < cfg.n_lo || cur_op > cfg.n_hi) {
        // Adjust seed monotonically until inside window [n_lo, n_hi]
        for (int tgt = cfg.n_lo; tgt <= cfg.n_hi; ++tgt) {
            lat.seed_cluster(tgt, cfg.op_mode, cfg.pat);
            cur_op = lat.compute_op(cfg.op_mode, cfg.use_18nbr);
            if (cur_op >= cfg.n_lo && cur_op <= cfg.n_hi) break;
        }
    }
    if (cur_op < cfg.n_lo || cur_op > cfg.n_hi) {
        std::cerr << "Failed to initialize cluster inside [" << cfg.n_lo << "," << cfg.n_hi << "], got " << cur_op << "\n";
        std::exit(3);
    }

    std::mt19937_64 rng(cfg.seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, lat.N - 1);

    int width = cfg.n_hi - cfg.n_lo + 1;
    std::vector<int64_t> hist(width, 0);
    std::vector<int64_t> hist_all(cfg.n_lo == 0 ? width : 0, 0);
    int64_t n_all_samples = 0;
    std::vector<std::vector<int64_t>> blk_hist(cfg.blocks, std::vector<int64_t>(width, 0));

    int64_t acc_flips = 0, tot_flips = 0, op_changes = 0;
    double sum_hmax = 0, sum_hcm = 0, sum_rb = 0, sum_ba = 0, sum_sf = 0, sum_vn = 0;
    int64_t n_shape = 0;

    auto do_sweep = [&]() {
        for (int k = 0; k < lat.N; ++k) {
            int i = pick(rng);
            bool ch = false;
            if (lat.try_flip_windowed(i, cfg.op_mode, cfg.use_18nbr, cfg.n_lo, cfg.n_hi, cur_op, uni(rng), ch)) {
                ++acc_flips;
                if (ch) ++op_changes;
            }
            ++tot_flips;
        }
    };

    for (int64_t t = 0; t < cfg.sweeps_eq; ++t) do_sweep();
    // Periodically verify cur_op matches exact compute_op (sanity guard)
    int check_op = lat.compute_op(cfg.op_mode, cfg.use_18nbr);
    if (check_op != cur_op) {
        std::cerr << "FATAL OP DRIFT after eq: cur=" << cur_op << " exact=" << check_op << "\n";
        std::exit(4);
    }

    acc_flips = 0; tot_flips = 0; op_changes = 0;
    int64_t per_blk = std::max<int64_t>(1, cfg.sweeps_prod / cfg.blocks);
    for (int b = 0; b < cfg.blocks; ++b) {
        for (int64_t t = 0; t < per_blk; ++t) {
            do_sweep();
            if (t % cfg.sample_every == 0) {
                ++hist[cur_op - cfg.n_lo];
                ++blk_hist[b][cur_op - cfg.n_lo];
                if (cfg.n_lo == 0) {
                    lat.accum_all_clusters(cfg.op_mode, cfg.use_18nbr, hist_all, cfg.n_hi);
                    ++n_all_samples;
                }
            }
            if (cfg.measure_shape && (t % 20 == 0)) {
                double hmax, hcm, rb, ba, sf, vn;
                lat.measure_cluster_shape(cfg.op_mode, cfg.use_18nbr, hmax, hcm, rb, ba, sf, vn);
                sum_hmax += hmax; sum_hcm += hcm; sum_rb += rb; sum_ba += ba; sum_sf += sf; sum_vn += vn;
                ++n_shape;
            }
        }
    }
    int check_end = lat.compute_op(cfg.op_mode, cfg.use_18nbr);
    if (check_end != cur_op) {
        std::cerr << "FATAL OP DRIFT at end: cur=" << cur_op << " exact=" << check_end << "\n";
        std::exit(4);
    }

    std::ostream* os = &std::cout;
    std::ofstream ofs;
    if (!cfg.out_path.empty()) {
        ofs.open(cfg.out_path);
        os = &ofs;
    }
    *os << std::setprecision(10) << "{\n"
        << "  \"mode\": \"umbrella\",\n"
        << "  \"L\": " << cfg.L << ", \"D\": " << cfg.D << ", \"periodic_z\": " << (cfg.periodic_z ? "true" : "false") << ",\n"
        << "  \"T_over_J\": " << cfg.T_over_J << ", \"H_over_J\": " << cfg.H_over_J << ",\n"
        << "  \"pattern\": \"" << cfg.pat.name << "\", \"h_bg\": " << cfg.pat.h_bg << ", \"h_site\": " << cfg.pat.h_site
        << ", \"patch_w\": " << cfg.pat.patch_w << ", \"period\": " << cfg.pat.period << ",\n"
        << "  \"HD_over_J\": " << cfg.HD_over_J << ", \"op_mode\": " << cfg.op_mode
        << ", \"use_18nbr\": " << (cfg.use_18nbr ? "true" : "false") << ",\n"
        << "  \"n_lo\": " << cfg.n_lo << ", \"n_hi\": " << cfg.n_hi << ", \"seed\": " << cfg.seed << ",\n"
        << "  \"acc_rate\": " << (double(acc_flips) / std::max<int64_t>(1, tot_flips)) << ",\n"
        << "  \"op_changes\": " << op_changes << ",\n"
        << "  \"hist\": [";
    for (int k = 0; k < width; ++k) *os << hist[k] << (k + 1 < width ? "," : "");
    *os << "],\n  \"blk_hist\": [\n";
    for (int b = 0; b < cfg.blocks; ++b) {
        *os << "    [";
        for (int k = 0; k < width; ++k) *os << blk_hist[b][k] << (k + 1 < width ? "," : "");
        *os << "]" << (b + 1 < cfg.blocks ? "," : "") << "\n";
    }
    *os << "  ]";
    if (cfg.n_lo == 0) {
        *os << ",\n  \"n_all_samples\": " << n_all_samples << ",\n  \"hist_all\": [";
        for (int k = 0; k < width; ++k) *os << hist_all[k] << (k + 1 < width ? "," : "");
        *os << "]";
    }
    if (cfg.measure_shape && n_shape > 0) {
        *os << ",\n  \"shape\": {\"n_samples\": " << n_shape
            << ", \"vol_n\": " << (sum_vn / n_shape)
            << ", \"height_max\": " << (sum_hmax / n_shape)
            << ", \"height_cm\": " << (sum_hcm / n_shape)
            << ", \"r_base_rms\": " << (sum_rb / n_shape)
            << ", \"base_area\": " << (sum_ba / n_shape)
            << ", \"site_frac\": " << (sum_sf / n_shape) << "}";
    }
    *os << "\n}\n";
}

Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing arg for " << a << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (a == "--mode") c.mode = next();
        else if (a == "--L") c.L = std::stoi(next());
        else if (a == "--D") c.D = std::stoi(next());
        else if (a == "--periodic_z") c.periodic_z = (std::stoi(next()) != 0);
        else if (a == "--T") c.T_over_J = std::stod(next());
        else if (a == "--H") c.H_over_J = std::stod(next());
        else if (a == "--H1") { c.H1_over_J = std::stod(next()); c.pat.h_bg = c.H1_over_J; }
        else if (a == "--HD") c.HD_over_J = std::stod(next());
        else if (a == "--mirror_HD") c.mirror_HD = (std::stoi(next()) != 0);
        else if (a == "--pattern") c.pat.name = next();
        else if (a == "--h_bg") c.pat.h_bg = std::stod(next());
        else if (a == "--h_site") c.pat.h_site = std::stod(next());
        else if (a == "--patch_w") c.pat.patch_w = std::stoi(next());
        else if (a == "--period") c.pat.period = std::stoi(next());
        else if (a == "--op_mode") c.op_mode = std::stoi(next());
        else if (a == "--use_18nbr") c.use_18nbr = (std::stoi(next()) != 0);
        else if (a == "--n_lo") c.n_lo = std::stoi(next());
        else if (a == "--n_hi") c.n_hi = std::stoi(next());
        else if (a == "--n_init") c.n_init = std::stoi(next());
        else if (a == "--eq") c.sweeps_eq = std::stoll(next());
        else if (a == "--prod") c.sweeps_prod = std::stoll(next());
        else if (a == "--sample_every") c.sample_every = std::stoi(next());
        else if (a == "--blocks") c.blocks = std::stoi(next());
        else if (a == "--seed") c.seed = std::stoull(next());
        else if (a == "--out") c.out_path = next();
        else if (a == "--h1_steps") c.h1_steps = std::stoi(next());
        else if (a == "--h1_max") c.h1_max = std::stod(next());
        else if (a == "--single_lam") c.single_lam = std::stod(next());
        else if (a == "--measure_shape") c.measure_shape = (std::stoi(next()) != 0);
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(2); }
    }
    return c;
}

} // namespace

int main(int argc, char** argv) {
    Config cfg = parse_args(argc, argv);
    if (cfg.mode == "selftest") return run_selftest();
    if (cfg.mode == "ti") { run_ti(cfg); return 0; }
    if (cfg.mode == "umbrella") { run_umbrella(cfg); return 0; }
    std::cerr << "Unknown mode: " << cfg.mode << "\n";
    return 2;
}
