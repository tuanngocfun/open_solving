#include <algorithm>
#include <atomic>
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
#include <thread>
#include <tuple>
#include <vector>

using namespace std;

// Wave 46 Specialist W46-S6:
// core_cmax_joint_v5.cpp — Exact bitset branch-and-bound engine for G_{720} C10 / C11:
//   Upgrades over v4:
//     1. Exact scalar-multiplication symmetry breaking under (Z/M_eff Z)^* stabilizing
//        the fixed pair (c_{fix_i}=0, c_{fix_j}=0) with dynamic stabilizer tracking.
//     2. All-depth exact admissible lookahead:
//        - dfs_max: zero-cost parent submodular upper bound (parent_max_g[k]) + all-depth
//          submodular lookahead (smallest cosets first, both-direction early exit) +
//          best-coset hint checked first.
//        - dfs_min: all-depth min-gain lookahead (largest cosets first) + best-coset hint.
//     3. Deeper exact gain ordering (depth <= 4).
//     4. Optional 2-thread (or N-thread via env CORE_V5_THREADS) parallel root split
//        with atomic shared incumbent bound for large queries (n >= 65536, R >= 8).
//     5. Full compatibility with v4 CLI and I/O format.
//
// CLI: ./core_cmax_joint_v5 [max_nodes] [brute]
//   max_nodes = 0 => unlimited (exact)
//   brute = 1     => disable ALL pruning and symmetry breaking (for differential fuzzing)

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int coset_sz;
    int n_cosets;
    vector<int> vals;       // exact residue c in [0, e) for each nonempty coset
    vector<int> val_to_idx; // size e, maps residue c -> index in [0, n_cosets) or -1
    vector<uint64_t> data;  // n_cosets * W words (W padded to multiple of 8 for AVX-512)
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

    int dc = gcd_int(g1p, g2p);
    int g2c = g2p / dc;
    int lcm_y = g1p * g2c;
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
        int y0 = r1 + g1p * k;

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

// Returns true if popcount(a & ~b) >= limit (exact early exit in 64-word AVX-512 chunks)
static inline bool andnot_popcount_ge(const uint64_t* __restrict__ a,
                                      const uint64_t* __restrict__ b,
                                      int W, int limit) {
    if (limit <= 0) return true;
    int s = 0;
    int i = 0;
    for (; i + 64 <= W; i += 64) {
        for (int j = 0; j < 64; ++j) {
            s += __builtin_popcountll(a[i + j] & ~b[i + j]);
        }
        if (s >= limit) return true;
    }
    for (; i < W; ++i) {
        s += __builtin_popcountll(a[i] & ~b[i]);
    }
    return s >= limit;
}

// Returns min(popcount(a & ~b), limit) with exact early exit in 64-word chunks
static inline int andnot_popcount_cap(const uint64_t* __restrict__ a,
                                      const uint64_t* __restrict__ b,
                                      int W, int limit) {
    if (limit <= 0) return 0;
    int s = 0;
    int i = 0;
    for (; i + 64 <= W; i += 64) {
        for (int j = 0; j < 64; ++j) {
            s += __builtin_popcountll(a[i + j] & ~b[i + j]);
        }
        if (s >= limit) return s;
    }
    for (; i < W; ++i) {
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

// Compute canonical orbit representatives of an anchor's nonempty cosets under `stab`.
// For each orbit, outputs (coset_idx, sub_stabilizer) where sub_stabilizer fixes coset_val mod e.
struct OrbitRep {
    int coset_idx;
    int coset_val;
    vector<int> sub_stab;
};

static vector<OrbitRep> compute_orbits(const CosetSet& an, const vector<int>& stab) {
    int e = an.e;
    int nc = an.n_cosets;
    vector<OrbitRep> reps;
    if (stab.size() <= 1 || nc <= 1) {
        reps.reserve(nc);
        for (int c = 0; c < nc; ++c) {
            reps.push_back({c, an.vals[c], {}});
        }
        return reps;
    }
    vector<uint8_t> seen(e, 0);
    reps.reserve(nc);
    for (int c = 0; c < nc; ++c) {
        int val = an.vals[c];
        if (seen[val]) continue;
        // Mark entire orbit
        vector<int> sub;
        sub.reserve(stab.size());
        for (int u : stab) {
            int mv = static_cast<int>((1LL * u * val) % e);
            seen[mv] = 1;
            if (mv == val) sub.push_back(u);
        }
        if (sub.size() <= 1) sub.clear();
        reps.push_back({c, val, move(sub)});
    }
    return reps;
}

struct RootTask {
    vector<uint64_t> buf;
    int cur_pc;
    int start_depth;
    vector<int> stab;
};

static inline bool atomic_min_update(atomic<int>& target, int val) {
    int cur = target.load(memory_order_relaxed);
    while (val < cur) {
        if (target.compare_exchange_weak(cur, val, memory_order_relaxed)) return true;
    }
    return false;
}

static inline bool atomic_max_update(atomic<int>& target, int val) {
    int cur = target.load(memory_order_relaxed);
    while (val > cur) {
        if (target.compare_exchange_weak(cur, val, memory_order_relaxed)) return true;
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

    const char* prof_env = getenv("CORE_V5_PROF");
    bool prof = (prof_env != nullptr && prof_env[0] == '1');

    int n_threads = 2;
    const char* thr_env = getenv("CORE_V5_THREADS");
    if (thr_env != nullptr) {
        int tv = atoi(thr_env);
        if (tv >= 1 && tv <= 16) n_threads = tv;
    }
    unsigned hw = thread::hardware_concurrency();
    if (hw >= 1 && static_cast<unsigned>(n_threads) > hw) n_threads = static_cast<int>(hw);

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
    const size_t MAX_CACHE_ENTRIES = 64;
    vector<pair<int, int>> tmp_coords;
    tmp_coords.reserve(static_cast<size_t>(M) * M);

    // Cache unit groups (Z/M_eff Z)^*
    map<int, vector<int>> units_cache;
    auto get_units = [&](int mod) -> const vector<int>& {
        auto it = units_cache.find(mod);
        if (it != units_cache.end()) return it->second;
        vector<int> u;
        for (int x = 1; x < mod; ++x) {
            if (gcd_int(x, mod) == 1) u.push_back(x);
        }
        if (u.empty()) u.push_back(1);
        auto [ins_it, _] = units_cache.emplace(mod, move(u));
        return ins_it->second;
    };

    double t_coords_total = 0.0;
    double t_anchor_total = 0.0;
    double t_dfs_total = 0.0;
    long long cache_hits = 0;

    for (int qi = 0; qi < q_count; ++qi) {
        int mode, g1, a1, b1, g2, a2, b2;
        if (!(cin >> mode >> g1 >> a1 >> b1 >> g2 >> a2 >> b2)) return 2;

        auto t0 = chrono::steady_clock::now();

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
                if (has_empty) continue;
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
            cs.vals = nonempty;
            cs.val_to_idx.assign(e, -1);
            cs.data.resize(static_cast<size_t>(cs.n_cosets) * W, 0ULL);
            for (int j = 0; j < cs.n_cosets; ++j) {
                cs.val_to_idx[nonempty[j]] = j;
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

        // Unpruned exact brute force mode (for differential fuzzing)
        if (brute) {
            vector<uint64_t> stack_buf(static_cast<size_t>(R + 1) * W, 0ULL);
            memcpy(stack_buf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));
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

        // Check if scalar-multiplication symmetry is valid:
        // H is always invariant under u * (x, y) for u in (Z/M_eff Z)^*, and
        // c_{fix_i}=0, c_{fix_j}=0 are fixed by all u.
        // We compute the initial stabilizer group (Z/M_eff Z)^* modulo lcm of rest[d].e for d<4.
        bool use_sym = (R >= 1);
        vector<int> root_stab;
        if (use_sym) {
            // Compute modulus = lcm of rest[d].e for d < min(R, 4)
            // Only units u in (Z/M_eff Z)^* matter; reduce mod sym_mod only if sym_mod | M_eff.
            int sym_mod = 1;
            for (int d = 0; d < min(R, 4); ++d) sym_mod = lcm_int(sym_mod, anchors[rest[d]].e);
            if (sym_mod > 1 && (M_eff % sym_mod == 0)) {
                const auto& ufull = get_units(M_eff);
                vector<uint8_t> seen_u(sym_mod, 0);
                for (int u : ufull) {
                    int r = u % sym_mod;
                    if (!seen_u[r]) {
                        seen_u[r] = 1;
                        root_stab.push_back(r);
                    }
                }
            } else {
                // Fallback: always valid negation symmetry u = -1
                root_stab = {1, -1};
                use_sym = false; // compute_orbits assumes positive mod e; disable if not divisor
            }
        }

        atomic<int> shared_best(gpc);
        atomic<long long> shared_visited(0);
        atomic<long long> shared_nodes(0);
        atomic<bool> timed_out(false);

        // Worker function running DFS starting from a RootTask
        auto run_worker = [&](const vector<RootTask>& tasks, atomic<size_t>& next_task) {
            vector<uint64_t> stack_buf(static_cast<size_t>(R + 1) * W, 0ULL);
            vector<vector<pair<int, int>>> ord_ws(R);
            for (int d = 0; d < R; ++d) ord_ws[d].reserve(anchors[rest[d]].n_cosets);
            // Per-depth hint for best coset in lookahead (improves early exit)
            vector<vector<int>> hint_ws(R + 1, vector<int>(R, 0));
            // Per-depth submodular upper bound array for dfs_max: parent_max_g[d][k] >= max_c gain(k, c)
            vector<vector<int>> pmg_ws(R + 1, vector<int>(R, 0));
            for (int k = 0; k < R; ++k) pmg_ws[0][k] = anchors[rest[k]].coset_sz;

            long long local_nodes = 0;
            long long local_visited = 0;

            auto check_node_limit = [&]() -> bool {
                if (max_nodes <= 0) return false;
                if ((++local_nodes & 1023) == 0) {
                    long long tot = shared_nodes.fetch_add(1024, memory_order_relaxed) + 1024;
                    if (tot > max_nodes) {
                        timed_out.store(true, memory_order_relaxed);
                        return true;
                    }
                    return timed_out.load(memory_order_relaxed);
                }
                return false;
            };

            if (mode == 0) {
                int best_min = shared_best.load(memory_order_relaxed);
                function<void(int, int, const vector<int>*)> dfs_min =
                    [&](int depth, int cur_pc, const vector<int>* stab) {
                    if (timed_out.load(memory_order_relaxed)) return;
                    if (check_node_limit()) return;
                    int gb = shared_best.load(memory_order_relaxed);
                    if (gb < best_min) best_min = gb;
                    if (cur_pc >= best_min) return;
                    if (depth == R) {
                        if (atomic_min_update(shared_best, cur_pc)) {
                            best_min = cur_pc;
                            local_visited++;
                        }
                        return;
                    }
                    const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];

                    if (depth == R - 1) {
                        const CosetSet& an = anchors[rest[depth]];
                        int lim = best_min - cur_pc;
                        if (lim <= 0) return;
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int g = andnot_popcount_cap(&an.data[static_cast<size_t>(c) * W], src, W, lim);
                            if (g < lim) {
                                int npc = cur_pc + g;
                                if (atomic_min_update(shared_best, npc)) {
                                    best_min = npc;
                                    lim = best_min - cur_pc;
                                    local_visited++;
                                    if (lim <= 0) return;
                                }
                            }
                        }
                        return;
                    }

                    // All-depth exact admissible lower bound: rest is sorted by coset_sz DESCENDING,
                    // so iterate forward and break as soon as coset_sz < need_rem (min_g <= coset_sz).
                    int need_rem = best_min - cur_pc;
                    if (R - depth <= 10) {
                        const auto& ph = hint_ws[depth];
                        auto& ch = hint_ws[depth + 1];
                        for (int k = depth + 1; k < R; ++k) {
                            const CosetSet& ak = anchors[rest[k]];
                            if (ak.coset_sz < need_rem) break;
                            int h = ph[k];
                            int min_g = andnot_popcount_cap(&ak.data[static_cast<size_t>(h) * W], src, W, need_rem);
                            int best_h = h;
                            if (min_g >= need_rem) {
                                for (int c = 0; c < ak.n_cosets; ++c) {
                                    if (c == h) continue;
                                    int g = andnot_popcount_cap(&ak.data[static_cast<size_t>(c) * W], src, W, need_rem);
                                    if (g < need_rem) {
                                        min_g = g;
                                        best_h = c;
                                        break;
                                    }
                                }
                            }
                            ch[k] = best_h;
                            if (min_g >= need_rem) return;
                        }
                    }

                    const CosetSet& an = anchors[rest[depth]];
                    uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];

                    if (stab != nullptr && stab->size() > 1 && depth <= 3) {
                        auto orbs = compute_orbits(an, *stab);
                        auto& ord = ord_ws[depth];
                        ord.clear();
                        int lim = best_min - cur_pc;
                        for (size_t oi = 0; oi < orbs.size(); ++oi) {
                            int c = orbs[oi].coset_idx;
                            int g = andnot_popcount_cap(&an.data[static_cast<size_t>(c) * W], src, W, lim);
                            if (g < lim) ord.emplace_back(g, static_cast<int>(oi));
                        }
                        sort(ord.begin(), ord.end());
                        for (const auto& go : ord) {
                            if (cur_pc + go.first >= best_min) break;
                            const auto& rep = orbs[go.second];
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(rep.coset_idx) * W], W);
                            if (npc < best_min) {
                                dfs_min(depth + 1, npc, rep.sub_stab.empty() ? nullptr : &rep.sub_stab);
                                int gb2 = shared_best.load(memory_order_relaxed);
                                if (gb2 < best_min) best_min = gb2;
                            }
                            if (timed_out.load(memory_order_relaxed)) return;
                        }
                    } else if (depth <= 4) {
                        auto& ord = ord_ws[depth];
                        ord.clear();
                        int lim = best_min - cur_pc;
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int g = andnot_popcount_cap(&an.data[static_cast<size_t>(c) * W], src, W, lim);
                            if (g < lim) ord.emplace_back(g, c);
                        }
                        sort(ord.begin(), ord.end());
                        for (const auto& gc : ord) {
                            if (cur_pc + gc.first >= best_min) break;
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                            dfs_min(depth + 1, npc, nullptr);
                            int gb2 = shared_best.load(memory_order_relaxed);
                            if (gb2 < best_min) best_min = gb2;
                            if (timed_out.load(memory_order_relaxed)) return;
                        }
                    } else {
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int lim = best_min - cur_pc;
                            if (lim <= 0) return;
                            int g = andnot_popcount_cap(&an.data[static_cast<size_t>(c) * W], src, W, lim);
                            if (g < lim) {
                                const uint64_t* ac = &an.data[static_cast<size_t>(c) * W];
                                for (int wi = 0; wi < W; ++wi) dst[wi] = src[wi] | ac[wi];
                                dfs_min(depth + 1, cur_pc + g, nullptr);
                                int gb2 = shared_best.load(memory_order_relaxed);
                                if (gb2 < best_min) best_min = gb2;
                                if (timed_out.load(memory_order_relaxed)) return;
                            }
                        }
                    }
                };

                while (true) {
                    size_t ti = next_task.fetch_add(1, memory_order_relaxed);
                    if (ti >= tasks.size() || timed_out.load(memory_order_relaxed)) break;
                    const auto& t = tasks[ti];
                    memcpy(&stack_buf[static_cast<size_t>(t.start_depth) * W],
                           t.buf.data(), static_cast<size_t>(W) * sizeof(uint64_t));
                    dfs_min(t.start_depth, t.cur_pc, t.stab.empty() ? nullptr : &t.stab);
                }
            } else {
                int best_max = shared_best.load(memory_order_relaxed);
                function<void(int, int, const vector<int>*)> dfs_max =
                    [&](int depth, int cur_pc, const vector<int>* stab) {
                    if (timed_out.load(memory_order_relaxed) || best_max == n) return;
                    if (check_node_limit()) return;
                    int gb = shared_best.load(memory_order_relaxed);
                    if (gb > best_max) best_max = gb;
                    if (best_max == n) return;
                    if (cur_pc == n) {
                        if (atomic_max_update(shared_best, n)) {
                            best_max = n;
                            local_visited++;
                        }
                        return;
                    }
                    if (cur_pc + suf_max[depth] <= best_max) return;
                    if (depth == R) {
                        if (atomic_max_update(shared_best, cur_pc)) {
                            best_max = cur_pc;
                            local_visited++;
                        }
                        return;
                    }
                    const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];

                    if (depth == R - 1) {
                        const CosetSet& an = anchors[rest[depth]];
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int npc = cur_pc + andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                            if (npc > best_max) {
                                if (atomic_max_update(shared_best, npc)) {
                                    best_max = npc;
                                    local_visited++;
                                    if (best_max == n) return;
                                }
                            }
                        }
                        return;
                    }

                    // All-depth exact admissible submodular union-bound lookahead with
                    // BOTH-direction early exit, parent submodular upper bounds, and best-coset hint.
                    int need_gain = (best_max - cur_pc) + 1;
                    const auto& pmg = pmg_ws[depth];
                    auto& cmg = pmg_ws[depth + 1];
                    int pmg_sum = 0;
                    for (int k = depth; k < R; ++k) pmg_sum += pmg[k];
                    if (pmg_sum < need_gain) return;

                    const auto& ph = hint_ws[depth];
                    auto& ch = hint_ws[depth + 1];
                    int checked_ub = 0;
                    int rem_pmg = pmg_sum;
                    for (int k = depth; k < R; ++k) {
                        const CosetSet& ak = anchors[rest[k]];
                        rem_pmg -= pmg[k];
                        int h = ph[k];
                        int max_g = andnot_popcount(&ak.data[static_cast<size_t>(h) * W], src, W);
                        int best_h = h;
                        int cap_k = pmg[k];
                        if (checked_ub + max_g < need_gain && max_g < cap_k) {
                            for (int c = 0; c < ak.n_cosets; ++c) {
                                if (c == h) continue;
                                int g = andnot_popcount(&ak.data[static_cast<size_t>(c) * W], src, W);
                                if (g > max_g) {
                                    max_g = g;
                                    best_h = c;
                                    if (checked_ub + max_g >= need_gain || max_g == cap_k) break;
                                }
                            }
                        }
                        // If we didn't early-exit on need_gain, max_g is a valid tight bound for k
                        ch[k] = best_h;
                        cmg[k] = (checked_ub + max_g >= need_gain) ? cap_k : max_g;
                        checked_ub += max_g;
                        if (checked_ub >= need_gain) {
                            // Propagate parent bounds to unchecked remaining anchors
                            for (int j = k + 1; j < R; ++j) {
                                cmg[j] = pmg[j];
                                ch[j] = ph[j];
                            }
                            break;
                        }
                        if (checked_ub + rem_pmg < need_gain) return;
                    }
                    if (checked_ub < need_gain) return;

                    // Zero-cost suffix upper bound from cmg for children
                    int rem_cmg = 0;
                    for (int k = depth + 1; k < R; ++k) rem_cmg += cmg[k];

                    const CosetSet& an = anchors[rest[depth]];
                    uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];

                    if (stab != nullptr && stab->size() > 1 && depth <= 3) {
                        auto orbs = compute_orbits(an, *stab);
                        auto& ord = ord_ws[depth];
                        ord.clear();
                        for (size_t oi = 0; oi < orbs.size(); ++oi) {
                            int c = orbs[oi].coset_idx;
                            int g = andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                            if (cur_pc + g + rem_cmg > best_max) ord.emplace_back(g, static_cast<int>(oi));
                        }
                        sort(ord.begin(), ord.end(), greater<pair<int, int>>());
                        for (const auto& go : ord) {
                            if (cur_pc + go.first + rem_cmg <= best_max) break;
                            const auto& rep = orbs[go.second];
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(rep.coset_idx) * W], W);
                            if (npc + rem_cmg > best_max) {
                                dfs_max(depth + 1, npc, rep.sub_stab.empty() ? nullptr : &rep.sub_stab);
                                int gb2 = shared_best.load(memory_order_relaxed);
                                if (gb2 > best_max) best_max = gb2;
                            }
                            if (best_max == n || timed_out.load(memory_order_relaxed)) return;
                        }
                    } else if (depth <= 4) {
                        auto& ord = ord_ws[depth];
                        ord.clear();
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int g = andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                            if (cur_pc + g + rem_cmg > best_max) ord.emplace_back(g, c);
                        }
                        sort(ord.begin(), ord.end(), greater<pair<int, int>>());
                        for (const auto& gc : ord) {
                            if (cur_pc + gc.first + rem_cmg <= best_max) break;
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                            dfs_max(depth + 1, npc, nullptr);
                            int gb2 = shared_best.load(memory_order_relaxed);
                            if (gb2 > best_max) best_max = gb2;
                            if (best_max == n || timed_out.load(memory_order_relaxed)) return;
                        }
                    } else {
                        for (int c = 0; c < an.n_cosets; ++c) {
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                            if (npc + rem_cmg > best_max) {
                                dfs_max(depth + 1, npc, nullptr);
                                int gb2 = shared_best.load(memory_order_relaxed);
                                if (gb2 > best_max) best_max = gb2;
                                if (best_max == n || timed_out.load(memory_order_relaxed)) return;
                            }
                        }
                    }
                };

                while (true) {
                    size_t ti = next_task.fetch_add(1, memory_order_relaxed);
                    if (ti >= tasks.size() || timed_out.load(memory_order_relaxed) || best_max == n) break;
                    const auto& t = tasks[ti];
                    memcpy(&stack_buf[static_cast<size_t>(t.start_depth) * W],
                           t.buf.data(), static_cast<size_t>(W) * sizeof(uint64_t));
                    dfs_max(t.start_depth, t.cur_pc, t.stab.empty() ? nullptr : &t.stab);
                }
            }

            if (local_nodes > 0) shared_nodes.fetch_add(local_nodes & 1023, memory_order_relaxed);
            if (local_visited > 0) shared_visited.fetch_add(local_visited, memory_order_relaxed);
        };

        // Build root tasks (parallelize depth 0 -> depth 1 for large queries)
        vector<RootTask> tasks;
        bool do_parallel = (n_threads > 1 && n >= 65536 && R >= 8 && max_nodes == 0);
        if (do_parallel) {
            const CosetSet& an0 = anchors[rest[0]];
            auto orbs0 = (use_sym && root_stab.size() > 1)
                ? compute_orbits(an0, root_stab)
                : vector<OrbitRep>{};
            if (orbs0.empty()) {
                for (int c = 0; c < an0.n_cosets; ++c) orbs0.push_back({c, an0.vals[c], {}});
            }
            // If depth 0 only has 2 orbits and R >= 9, expand one more level to feed all threads cleanly
            if (orbs0.size() <= static_cast<size_t>(n_threads) && R >= 2) {
                const CosetSet& an1 = anchors[rest[1]];
                for (const auto& rep0 : orbs0) {
                    vector<uint64_t> buf0(W, 0ULL);
                    or_copy_popcount(buf0.data(), base.data(),
                                     &an0.data[static_cast<size_t>(rep0.coset_idx) * W], W);
                    auto orbs1 = (!rep0.sub_stab.empty())
                        ? compute_orbits(an1, rep0.sub_stab)
                        : vector<OrbitRep>{};
                    if (orbs1.empty()) {
                        for (int c = 0; c < an1.n_cosets; ++c) orbs1.push_back({c, an1.vals[c], {}});
                    }
                    for (const auto& rep1 : orbs1) {
                        RootTask rt;
                        rt.buf.resize(W, 0ULL);
                        rt.cur_pc = or_copy_popcount(rt.buf.data(), buf0.data(),
                                                     &an1.data[static_cast<size_t>(rep1.coset_idx) * W], W);
                        rt.start_depth = 2;
                        rt.stab = rep1.sub_stab;
                        tasks.push_back(move(rt));
                    }
                }
            } else {
                for (const auto& rep0 : orbs0) {
                    RootTask rt;
                    rt.buf.resize(W, 0ULL);
                    rt.cur_pc = or_copy_popcount(rt.buf.data(), base.data(),
                                                 &an0.data[static_cast<size_t>(rep0.coset_idx) * W], W);
                    rt.start_depth = 1;
                    rt.stab = rep0.sub_stab;
                    tasks.push_back(move(rt));
                }
            }
            // Sort tasks by best promising first
            if (mode == 0) {
                sort(tasks.begin(), tasks.end(), [](const RootTask& x, const RootTask& y) {
                    return x.cur_pc < y.cur_pc;
                });
            } else {
                sort(tasks.begin(), tasks.end(), [](const RootTask& x, const RootTask& y) {
                    return x.cur_pc > y.cur_pc;
                });
            }
        } else {
            RootTask rt;
            rt.buf = base;
            rt.cur_pc = base_pc;
            rt.start_depth = 0;
            if (use_sym) rt.stab = root_stab;
            tasks.push_back(move(rt));
        }

        atomic<size_t> next_task(0);
        int actual_threads = do_parallel ? min(n_threads, static_cast<int>(tasks.size())) : 1;
        if (actual_threads > 1) {
            vector<thread> workers;
            workers.reserve(actual_threads);
            for (int ti = 0; ti < actual_threads; ++ti) {
                workers.emplace_back([&]() { run_worker(tasks, next_task); });
            }
            for (auto& th : workers) th.join();
        } else {
            run_worker(tasks, next_task);
        }

        int final_best = shared_best.load(memory_order_relaxed);
        long long final_visited = shared_visited.load(memory_order_relaxed);
        bool to = timed_out.load(memory_order_relaxed);
        cout << final_best << " " << n << " " << final_visited << " " << (to ? 1 : 0) << "\n";

        auto t3 = chrono::steady_clock::now();
        double dt_dfs = chrono::duration<double>(t3 - t2).count();
        t_dfs_total += dt_dfs;
        if (prof && dt_dfs > 0.2) {
            cerr << "SLOW q=" << qi << " mode=" << mode
                 << " g1=" << g1 << " g2=" << g2
                 << " n=" << n << " R=" << R
                 << " thr=" << actual_threads
                 << " tasks=" << tasks.size()
                 << " fix=(" << anchors[fix_i].p << "," << (fix_j >= 0 ? anchors[fix_j].p : -1) << ")"
                 << " dfs_s=" << dt_dfs << "\n";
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
