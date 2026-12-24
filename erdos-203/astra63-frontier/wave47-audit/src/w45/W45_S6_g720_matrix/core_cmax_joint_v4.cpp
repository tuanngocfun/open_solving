#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

using namespace std;

// Wave 45 Specialist W45-S6:
// core_cmax_joint_v4.cpp — Exact bitset branch-and-bound engine for G_{720}:
//   Upgrades over v3:
//     1. O(M_eff + n) CRT/linear-congruence subgroup generator replacing O(M_eff^2) double loop.
//     2. Fast subgroup coords cache keyed by (M_eff, g1, a1, b1, g2, a2, b2) so repeated
//        subgroups (e.g., mode=0 and mode=1) never rebuild coords.
//     3. Optional verbose profiling mode (env CORE_V4_PROF=1) to inspect slow queries.
//
// CLI: ./core_cmax_joint_v4 [max_nodes] [brute]
//   max_nodes = 0 => unlimited (exact)
//   brute = 1     => disable ALL pruning (unpruned exact enumeration for fuzzing)

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int coset_sz;
    int n_cosets;
    vector<uint64_t> data; // n_cosets * W words (W padded to multiple of 8 for AVX-512)
};

static inline int gcd_int(int a, int b) {
    a = (a < 0) ? -a : a;
    b = (b < 0) ? -b : b;
    while (b != 0) {
        int t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline int lcm_int(int a, int b) {
    if (a == 0 || b == 0) return 0;
    return (a / gcd_int(a, b)) * b;
}

// Extended Euclidean algorithm: returns g = gcd(a, b) >= 0 and finds x, y with a*x + b*y = g
static inline int ext_gcd(int a, int b, int& x, int& y) {
    if (b == 0) {
        if (a < 0) { x = -1; y = 0; return -a; }
        x = 1; y = 0; return a;
    }
    int x1 = 0, y1 = 0;
    int g = ext_gcd(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}

static inline int mod_norm(long long v, int m) {
    long long r = v % m;
    if (r < 0) r += m;
    return static_cast<int>(r);
}

static inline int mod_inv(int a, int m) {
    if (m == 1) return 0;
    int x = 0, y = 0;
    ext_gcd(mod_norm(a, m), m, x, y);
    return mod_norm(x, m);
}

// Generate all (x, y) in [0, M_eff)^2 such that:
//   (a1*x + b1*y) == 0 (mod g1)  AND  (a2*x + b2*y) == 0 (mod g2)
// in exact lexicographical order (x ascending, y ascending) in O(M_eff + n).
static void build_subgroup_coords(int M_eff, int g1, int a1, int b1, int g2, int a2, int b2,
                                  vector<pair<int, int>>& out) {
    out.clear();
    int a1n = mod_norm(a1, g1);
    int b1n = mod_norm(b1, g1);
    int a2n = mod_norm(a2, g2);
    int b2n = mod_norm(b2, g2);

    int d1 = gcd_int(b1n, g1);
    int g1p = g1 / d1;
    int inv1 = (g1p == 1) ? 0 : mod_inv(b1n / d1, g1p);

    int d2 = gcd_int(b2n, g2);
    int g2p = g2 / d2;
    int inv2 = (g2p == 1) ? 0 : mod_inv(b2n / d2, g2p);

    // Precompute CRT constants for combining y ≡ r1 (mod g1p) and y ≡ r2 (mod g2p)
    int dc = gcd_int(g1p, g2p);
    int g2c = g2p / dc;
    int lcm_y = g1p * g2c; // divides M_eff since g1, g2 divide M_eff
    int inv_g1p_c = (g2c == 1) ? 0 : mod_inv(g1p / dc, g2c);

    for (int x = 0; x < M_eff; ++x) {
        int rhs1 = mod_norm(-1LL * a1n * x, g1);
        if (rhs1 % d1 != 0) continue;
        int r1 = (g1p == 1) ? 0 : static_cast<int>((1LL * (rhs1 / d1) * inv1) % g1p);

        int rhs2 = mod_norm(-1LL * a2n * x, g2);
        if (rhs2 % d2 != 0) continue;
        int r2 = (g2p == 1) ? 0 : static_cast<int>((1LL * (rhs2 / d2) * inv2) % g2p);

        int diff = r2 - r1;
        if (diff % dc != 0) continue;
        int k = (g2c == 1) ? 0 : mod_norm(1LL * (diff / dc) * inv_g1p_c, g2c);
        int y0 = r1 + g1p * k; // guaranteed in [0, lcm_y)

        for (int y = y0; y < M_eff; y += lcm_y) {
            out.emplace_back(x, y);
        }
    }
}

static inline int popcount_vec(const uint64_t* __restrict__ v, int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) s += __builtin_popcountll(v[i]);
    return s;
}

static inline int or_copy_popcount(uint64_t* __restrict__ dst,
                                   const uint64_t* __restrict__ a,
                                   const uint64_t* __restrict__ b,
                                   int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) {
        uint64_t x = a[i] | b[i];
        dst[i] = x;
        s += __builtin_popcountll(x);
    }
    return s;
}

static inline int andnot_popcount(const uint64_t* __restrict__ a,
                                  const uint64_t* __restrict__ b,
                                  int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) {
        s += __builtin_popcountll(a[i] & ~b[i]);
    }
    return s;
}

static inline bool intersects(const uint64_t* __restrict__ a,
                              const uint64_t* __restrict__ b,
                              int W) {
    for (int i = 0; i < W; ++i) {
        if (a[i] & b[i]) return true;
    }
    return false;
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    long long max_nodes = 0;
    int brute = 0;
    if (argc >= 2) max_nodes = atoll(argv[1]);
    if (argc >= 3) brute = atoi(argv[2]);

    const char* prof_env = getenv("CORE_V4_PROF");
    bool prof = (prof_env != nullptr && prof_env[0] == '1');

    int M, k;
    if (!(cin >> M >> k)) return 1;
    vector<AnchorSpec> specs(k);
    for (int i = 0; i < k; ++i) {
        cin >> specs[i].p >> specs[i].e >> specs[i].a >> specs[i].b;
    }

    int q_count;
    if (!(cin >> q_count)) return 1;

    int M_specs = 1;
    for (const auto& sp : specs) {
        M_specs = lcm_int(M_specs, sp.e);
    }

    using CoordsKey = tuple<int, int, int, int, int, int, int>;
    map<CoordsKey, vector<pair<int, int>>> coords_cache;
    // Cap cache entries so memory stays bounded on giant sweeps
    const size_t MAX_CACHE_ENTRIES = 64;
    vector<pair<int, int>> tmp_coords;
    tmp_coords.reserve(static_cast<size_t>(M) * M);

    double t_coords_total = 0.0;
    double t_anchor_total = 0.0;
    double t_dfs_total = 0.0;
    long long cache_hits = 0;

    for (int qi = 0; qi < q_count; ++qi) {
        int mode, g1, a1, b1, g2, a2, b2;
        if (!(cin >> mode >> g1 >> a1 >> b1 >> g2 >> a2 >> b2)) return 2;

        auto t0 = chrono::steady_clock::now();

        // Exact period reduction: all subgroup & anchor congruences are periodic mod M_eff
        int M_eff = lcm_int(M_specs, g1);
        M_eff = lcm_int(M_eff, g2);
        if (M_eff <= 0 || M_eff > M || (M % M_eff != 0)) {
            M_eff = M;
        }

        CoordsKey ckey(M_eff, g1, a1, b1, g2, a2, b2);
        const vector<pair<int, int>>* coords_ptr = nullptr;
        auto it = coords_cache.find(ckey);
        if (it != coords_cache.end()) {
            coords_ptr = &it->second;
            cache_hits++;
        } else {
            build_subgroup_coords(M_eff, g1, a1, b1, g2, a2, b2, tmp_coords);
            // Only cache subgroups small enough to avoid excessive memory
            if (tmp_coords.size() <= 16384 && coords_cache.size() < MAX_CACHE_ENTRIES) {
                auto [ins_it, _] = coords_cache.emplace(ckey, tmp_coords);
                coords_ptr = &ins_it->second;
            } else {
                coords_ptr = &tmp_coords;
            }
        }
        const vector<pair<int, int>>& coords = *coords_ptr;

        auto t1 = chrono::steady_clock::now();
        t_coords_total += chrono::duration<double>(t1 - t0).count();

        int n = static_cast<int>(coords.size());
        if (n == 0) {
            cerr << "ERROR: empty subgroup for query " << qi << "\n";
            return 3;
        }
        int W_raw = (n + 63) >> 6;
        // Pad W to multiple of 8 uint64s (64 bytes) for clean SIMD vectorization
        int W = (W_raw + 7) & ~7;

        vector<CosetSet> anchors;
        anchors.reserve(k);
        bool full_single = false;

        for (const auto& sp : specs) {
            int e = sp.e;
            vector<uint64_t> tmp(static_cast<size_t>(e) * W, 0ULL);
            vector<int> counts(e, 0);
            for (int ix = 0; ix < n; ++ix) {
                int c = (sp.a * coords[ix].first + sp.b * coords[ix].second) % e;
                if (c < 0) c += e;
                tmp[static_cast<size_t>(c) * W + (ix >> 6)] |= (1ULL << (ix & 63));
                counts[c]++;
            }
            bool has_empty = false;
            int first_sz = -1;
            vector<int> nonempty;
            nonempty.reserve(e);
            for (int c = 0; c < e; ++c) {
                if (counts[c] == 0) {
                    has_empty = true;
                } else {
                    if (first_sz == -1) first_sz = counts[c];
                    else if (counts[c] != first_sz) {
                        cerr << "ERROR: non-uniform coset sizes for p=" << sp.p << " e=" << e << "\n";
                        return 4;
                    }
                    nonempty.push_back(c);
                }
            }
            if (mode == 0) {
                if (has_empty) continue; // safe lower bound for min
            } else {
                if (first_sz == n) {
                    full_single = true;
                    break;
                }
            }
            CosetSet cs;
            cs.p = sp.p;
            cs.e = e;
            cs.coset_sz = first_sz;
            cs.n_cosets = static_cast<int>(nonempty.size());
            cs.data.resize(static_cast<size_t>(cs.n_cosets) * W, 0ULL);
            for (int j = 0; j < cs.n_cosets; ++j) {
                memcpy(&cs.data[static_cast<size_t>(j) * W],
                       &tmp[static_cast<size_t>(nonempty[j]) * W],
                       static_cast<size_t>(W) * sizeof(uint64_t));
            }
            anchors.push_back(move(cs));
        }

        auto t2 = chrono::steady_clock::now();
        t_anchor_total += chrono::duration<double>(t2 - t1).count();

        if (mode == 1 && full_single) {
            cout << n << " " << n << " 1 0\n";
            continue;
        }
        if (anchors.empty()) {
            cout << 0 << " " << n << " 0 0\n";
            continue;
        }

        // Optimal jointly-surjective pair fixing by H-translation symmetry
        int na = static_cast<int>(anchors.size());
        int fix_i = 0, fix_j = -1;
        long long best_prod = anchors[0].n_cosets;
        for (int i = 0; i < na; ++i) {
            if (anchors[i].n_cosets > best_prod) {
                best_prod = anchors[i].n_cosets;
                fix_i = i;
                fix_j = -1;
            }
        }
        for (int i = 0; i < na; ++i) {
            const uint64_t* ci0 = anchors[i].data.data();
            for (int j = i + 1; j < na; ++j) {
                long long prod = 1LL * anchors[i].n_cosets * anchors[j].n_cosets;
                if (prod <= best_prod) continue;
                bool ok = true;
                for (int c = 0; c < anchors[j].n_cosets; ++c) {
                    const uint64_t* cj = &anchors[j].data[static_cast<size_t>(c) * W];
                    if (!intersects(ci0, cj, W)) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    best_prod = prod;
                    fix_i = i;
                    fix_j = j;
                }
            }
        }

        vector<uint64_t> base(W, 0ULL);
        int base_pc = 0;
        if (fix_j != -1) {
            base_pc = or_copy_popcount(base.data(), anchors[fix_i].data.data(), anchors[fix_j].data.data(), W);
        } else {
            memcpy(base.data(), anchors[fix_i].data.data(), static_cast<size_t>(W) * sizeof(uint64_t));
            base_pc = popcount_vec(base.data(), W);
        }

        vector<int> rest;
        rest.reserve(na);
        for (int i = 0; i < na; ++i) {
            if (i != fix_i && i != fix_j) rest.push_back(i);
        }
        // Smallest n_cosets (largest coset_sz) first
        sort(rest.begin(), rest.end(), [&](int x, int y) {
            if (anchors[x].n_cosets != anchors[y].n_cosets)
                return anchors[x].n_cosets < anchors[y].n_cosets;
            return anchors[x].e < anchors[y].e;
        });

        int R = static_cast<int>(rest.size());
        vector<int> suf_max(R + 1, 0);
        for (int i = R - 1; i >= 0; --i) {
            suf_max[i] = suf_max[i + 1] + anchors[rest[i]].coset_sz;
        }

        vector<uint64_t> stack_buf(static_cast<size_t>(R + 1) * W, 0ULL);
        memcpy(stack_buf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));

        // Unpruned exact brute force mode (for differential fuzzing)
        if (brute) {
            long long visited = 0;
            int best_val = (mode == 0) ? n : base_pc;
            function<void(int, int)> dfs_brute = [&](int depth, int cur_pc) {
                if (depth == R) {
                    visited++;
                    if (mode == 0) { if (cur_pc < best_val) best_val = cur_pc; }
                    else { if (cur_pc > best_val) best_val = cur_pc; }
                    return;
                }
                const CosetSet& an = anchors[rest[depth]];
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                for (int c = 0; c < an.n_cosets; ++c) {
                    int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                    dfs_brute(depth + 1, npc);
                }
            };
            dfs_brute(0, base_pc);
            cout << best_val << " " << n << " " << visited << " 0\n";
            continue;
        }

        // Valid greedy initial bound
        vector<uint64_t> gbuf(W), gnext(W);
        memcpy(gbuf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));
        int gpc = base_pc;
        for (int d = 0; d < R; ++d) {
            const CosetSet& an = anchors[rest[d]];
            int best_c = 0;
            int best_gain = (mode == 0) ? n + 1 : -1;
            for (int c = 0; c < an.n_cosets; ++c) {
                int gain = andnot_popcount(&an.data[static_cast<size_t>(c) * W], gbuf.data(), W);
                if (mode == 0) {
                    if (gain < best_gain) { best_gain = gain; best_c = c; }
                } else {
                    if (gain > best_gain) { best_gain = gain; best_c = c; }
                }
            }
            gpc = or_copy_popcount(gnext.data(), gbuf.data(), &an.data[static_cast<size_t>(best_c) * W], W);
            gbuf.swap(gnext);
        }

        // Per-depth ordering workspace to avoid heap allocations in DFS
        vector<vector<pair<int, int>>> ord_ws(R);
        for (int d = 0; d < R; ++d) ord_ws[d].reserve(anchors[rest[d]].n_cosets);

        long long visited = 0;
        long long nodes = 0;
        bool timed_out = false;

        if (mode == 0) {
            int best_min = gpc;
            function<void(int, int)> dfs_min = [&](int depth, int cur_pc) {
                if (timed_out) return;
                if (max_nodes > 0 && ++nodes > max_nodes) { timed_out = true; return; }
                if (cur_pc >= best_min) return;
                if (depth == R) {
                    best_min = cur_pc;
                    visited++;
                    return;
                }
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];

                // Immediate exact leaf evaluation for last anchor
                if (depth == R - 1) {
                    const CosetSet& an = anchors[rest[depth]];
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int npc = cur_pc + andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (npc < best_min) {
                            best_min = npc;
                            visited++;
                        }
                    }
                    return;
                }

                // Exact admissible lower bound: for every remaining anchor k > depth,
                // any completion must add at least min_c popcount(an[k][c] & ~src).
                // Sound at ALL depths; early exit on min_g < need_rem.
                int need_rem = best_min - cur_pc;
                if (R - depth <= 6) {
                    for (int k = depth + 1; k < R; ++k) {
                        const CosetSet& ak = anchors[rest[k]];
                        int min_g = ak.coset_sz + 1;
                        for (int c = 0; c < ak.n_cosets; ++c) {
                            int g = andnot_popcount(&ak.data[static_cast<size_t>(c) * W], src, W);
                            if (g < min_g) {
                                min_g = g;
                                if (min_g < need_rem) break;
                            }
                        }
                        if (min_g >= need_rem) return;
                    }
                }

                const CosetSet& an = anchors[rest[depth]];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                if (depth <= 3) {
                    auto& ord = ord_ws[depth];
                    ord.clear();
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int g = andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (cur_pc + g < best_min) ord.emplace_back(g, c);
                    }
                    sort(ord.begin(), ord.end());
                    for (const auto& gc : ord) {
                        if (cur_pc + gc.first >= best_min) break;
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                        dfs_min(depth + 1, npc);
                        if (timed_out) return;
                    }
                } else {
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                        if (npc < best_min) {
                            dfs_min(depth + 1, npc);
                            if (timed_out) return;
                        }
                    }
                }
            };
            dfs_min(0, base_pc);
            cout << best_min << " " << n << " " << visited << " " << (timed_out ? 1 : 0) << "\n";
        } else {
            int best_max = gpc;
            function<void(int, int)> dfs_max = [&](int depth, int cur_pc) {
                if (timed_out) return;
                if (max_nodes > 0 && ++nodes > max_nodes) { timed_out = true; return; }
                if (cur_pc == n) {
                    best_max = n;
                    visited++;
                    return;
                }
                if (cur_pc + suf_max[depth] <= best_max) return;
                if (depth == R) {
                    best_max = cur_pc;
                    visited++;
                    return;
                }
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];

                // Immediate exact leaf evaluation for last anchor
                if (depth == R - 1) {
                    const CosetSet& an = anchors[rest[depth]];
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int npc = cur_pc + andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (npc > best_max) {
                            best_max = npc;
                            visited++;
                            if (best_max == n) return;
                        }
                    }
                    return;
                }

                // Exact admissible submodular union-bound lookahead with BOTH-direction early exit
                int need_gain = (best_max - cur_pc) + 1;
                if (R - depth <= 8) {
                    int checked_ub = 0;
                    for (int k = depth; k < R; ++k) {
                        const CosetSet& ak = anchors[rest[k]];
                        int max_g = 0;
                        int rem_after_k = suf_max[k + 1];
                        for (int c = 0; c < ak.n_cosets; ++c) {
                            int g = andnot_popcount(&ak.data[static_cast<size_t>(c) * W], src, W);
                            if (g > max_g) {
                                max_g = g;
                                if (checked_ub + max_g >= need_gain) break;
                            }
                        }
                        checked_ub += max_g;
                        if (checked_ub >= need_gain) break;
                        if (checked_ub + rem_after_k < need_gain) return;
                    }
                    if (checked_ub < need_gain) return;
                }

                const CosetSet& an = anchors[rest[depth]];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                int rem_after = suf_max[depth + 1];
                if (depth <= 3) {
                    auto& ord = ord_ws[depth];
                    ord.clear();
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int g = andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (cur_pc + g + rem_after > best_max) ord.emplace_back(g, c);
                    }
                    sort(ord.begin(), ord.end(), greater<pair<int, int>>());
                    for (const auto& gc : ord) {
                        if (cur_pc + gc.first + rem_after <= best_max) break;
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                        dfs_max(depth + 1, npc);
                        if (best_max == n || timed_out) return;
                    }
                } else {
                    for (int c = 0; c < an.n_cosets; ++c) {
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                        if (npc + rem_after > best_max) {
                            dfs_max(depth + 1, npc);
                            if (best_max == n || timed_out) return;
                        }
                    }
                }
            };
            dfs_max(0, base_pc);
            cout << best_max << " " << n << " " << visited << " " << (timed_out ? 1 : 0) << "\n";
        }

        auto t3 = chrono::steady_clock::now();
        double dt_dfs = chrono::duration<double>(t3 - t2).count();
        t_dfs_total += dt_dfs;
        if (prof && dt_dfs > 0.5) {
            cerr << "SLOW q=" << qi << " mode=" << mode
                 << " g1=" << g1 << " g2=" << g2
                 << " n=" << n << " R=" << R
                 << " nodes=" << nodes << " dfs_s=" << dt_dfs << "\n";
        }
    }

    if (prof) {
        cerr << "PROF total: coords_s=" << t_coords_total
             << " anchor_s=" << t_anchor_total
             << " dfs_s=" << t_dfs_total
             << " cache_hits=" << cache_hits << "\n";
    }
    return 0;
}
