#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

// Wave 46 Specialist W46-S5:
// core_cmax_joint_v5.cpp — Exact bitset branch-and-bound engine targeting G_720:
//   1. Exact subgroup period reduction (M -> M_eff).
//   2. O(n) exact Hermite Normal Form (HNF) / CRT subgroup lattice enumerator
//      with __int128 overflow-safe modular arithmetic.
//   3. Exact subgroup & anchor-coset cache keyed by canonical (M_eff, d_y, d_x, s)
//      with 256 MiB cap.
//   4. **NEW**: Exact Iterative H-Translation Stabilizer Chain (multi-anchor
//      symmetry breaking)! Fixes coset orbit representatives across ALL
//      anchors while the stabilizer subgroup H_t acts non-trivially, achieving
//      up to 518,400x exact symmetry reduction on G_720 (vs 1,440x-2,880x in v4!).
//   5. **NEW**: L1-cache tiled (8 KiB = 1024 uint64_t) batch gain evaluation
//      so `src` stays hot in the 48 KiB L1d cache for G_720 (n=518,400, 64.8 KiB).
//   6. **NEW**: Early-exit bounded `andnot_popcount_lt` for mode=0 (MIN) pruning
//      plus extended exact lookahead thresholds & zero-allocation DFS workspace.
//   7. Optional unpruned mode (flag brute=1) for exact differential fuzzing.
//
// CLI: ./core_cmax_joint_v5 [max_nodes] [brute]
//   max_nodes = 0 => unlimited (exact)
//   brute = 1     => disable ALL pruning (unpruned exact enumeration for fuzzing)
// 100% backwards-compatible stdin/stdout interface with core_cmax_joint_v4.

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int a, b;              // normalized congruence coeffs mod e
    int coset_sz;
    int n_cosets;
    bool has_empty;
    vector<int> coset_vals; // actual residue class c in [0, e) for each stored coset j
    vector<uint64_t> data;  // n_cosets * W words (W padded to multiple of 8 for AVX-512)
};

struct SubgroupKey {
    int M_eff, d_y, d_x, s;
    bool operator==(const SubgroupKey& o) const noexcept {
        return M_eff == o.M_eff && d_y == o.d_y && d_x == o.d_x && s == o.s;
    }
};

struct SubgroupKeyHash {
    size_t operator()(const SubgroupKey& k) const noexcept {
        uint64_t h = static_cast<uint64_t>(static_cast<uint32_t>(k.M_eff));
        h = (h * 0x9e3779b97f4a7c15ULL) ^ static_cast<uint32_t>(k.d_y);
        h = (h * 0x9e3779b97f4a7c15ULL) ^ static_cast<uint32_t>(k.d_x);
        h = (h * 0x9e3779b97f4a7c15ULL) ^ static_cast<uint32_t>(k.s);
        return static_cast<size_t>(h ^ (h >> 30));
    }
};

struct CachedSubgroup {
    int n = 0;
    int W = 0;
    bool full_single = false;
    vector<CosetSet> anchors;
};

static inline int mod_pos(int64_t a, int m) {
    int r = static_cast<int>(a % m);
    return (r < 0) ? r + m : r;
}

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

static inline int64_t gcd_i64(int64_t a, int64_t b) {
    a = (a < 0) ? -a : a;
    b = (b < 0) ? -b : b;
    while (b != 0) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline int lcm_int(int a, int b) {
    if (a == 0 || b == 0) return 0;
    return (a / gcd_int(a, b)) * b;
}

static inline int64_t ext_gcd(int64_t a, int64_t b, int64_t& x, int64_t& y) {
    if (b == 0) {
        x = (a >= 0) ? 1 : -1;
        y = 0;
        return (a >= 0) ? a : -a;
    }
    int64_t x1 = 0, y1 = 0;
    int64_t g = ext_gcd(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}

// Compute canonical representation of { (x, y) : a*x + b*y == 0 (mod g) }:
//   y == 0 (mod d)  AND  x == r * (y / d) (mod m), with 0 <= r < m.
struct CongHNF {
    int64_t d;
    int64_t m;
    int64_t r;
};

static inline CongHNF solve_single_cong(int64_t a, int64_t b, int64_t g) {
    if (g <= 1) return {1, 1, 0};
    a %= g; if (a < 0) a += g;
    b %= g; if (b < 0) b += g;
    int64_t e = gcd_i64(gcd_i64(a, b), g);
    a /= e; b /= e; g /= e;
    if (g == 1) return {1, 1, 0};
    int64_t d = gcd_i64(a, g);
    int64_t m = g / d;
    if (m == 1) return {d, 1, 0};
    int64_t a1 = a / d;
    int64_t x = 0, y = 0;
    ext_gcd(a1, m, x, y);
    int64_t inv_a1 = x % m;
    if (inv_a1 < 0) inv_a1 += m;
    int64_t r = static_cast<int64_t>(((__int128)((-b % m + m) % m) * inv_a1) % m);
    return {d, m, r};
}

// Intersect two CongHNF sets using exact CRT with __int128 intermediate products.
static inline CongHNF intersect_cong(const CongHNF& c1, const CongHNF& c2) {
    int64_t d = (c1.d / gcd_i64(c1.d, c2.d)) * c2.d;
    int64_t A1 = static_cast<int64_t>(((__int128)c1.r * (d / c1.d)) % c1.m);
    int64_t A2 = static_cast<int64_t>(((__int128)c2.r * (d / c2.d)) % c2.m);
    int64_t g_m = gcd_i64(c1.m, c2.m);
    int64_t diff = (A1 - A2) % g_m;
    if (diff < 0) diff += g_m;
    int64_t h = gcd_i64(diff, g_m);
    int64_t t_step = g_m / h;
    int64_t d_y = d * t_step;

    int64_t B1 = static_cast<int64_t>(((__int128)A1 * t_step) % c1.m);
    int64_t B2 = static_cast<int64_t>(((__int128)A2 * t_step) % c2.m);
    int64_t m1_p = c1.m / g_m;
    int64_t m2_p = c2.m / g_m;
    int64_t d_x = m1_p * c2.m; // lcm(c1.m, c2.m)

    if (m2_p == 1) {
        int64_t s = B1 % d_x;
        if (s < 0) s += d_x;
        return {d_y, d_x, s};
    }
    int64_t x0 = 0, y0 = 0;
    ext_gcd(m1_p, m2_p, x0, y0);
    x0 %= m2_p;
    if (x0 < 0) x0 += m2_p;
    int64_t k = ((B2 - B1) / g_m) % m2_p;
    if (k < 0) k += m2_p;
    int64_t t = static_cast<int64_t>(((__int128)x0 * k) % m2_p);
    int64_t s = static_cast<int64_t>(((__int128)B1 + (__int128)c1.m * t) % d_x);
    if (s < 0) s += d_x;
    return {d_y, d_x, s};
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

// Early-exit exact bounded andnot popcount: returns exact count if < limit,
// otherwise returns a value >= limit as soon as the threshold is reached.
static inline int andnot_popcount_lt(const uint64_t* __restrict__ a,
                                     const uint64_t* __restrict__ b,
                                     int W,
                                     int limit) {
    int s = 0;
    for (int i = 0; i < W; i += 8) {
        s += __builtin_popcountll(a[i] & ~b[i])
           + __builtin_popcountll(a[i + 1] & ~b[i + 1])
           + __builtin_popcountll(a[i + 2] & ~b[i + 2])
           + __builtin_popcountll(a[i + 3] & ~b[i + 3])
           + __builtin_popcountll(a[i + 4] & ~b[i + 4])
           + __builtin_popcountll(a[i + 5] & ~b[i + 5])
           + __builtin_popcountll(a[i + 6] & ~b[i + 6])
           + __builtin_popcountll(a[i + 7] & ~b[i + 7]);
        if (s >= limit) return s;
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

// L1-cache tiled batch gain evaluation: computes gains[c] = popcount(coset[c] & ~src)
// for a list of allowed coset indices `c_list`, keeping each 8 KiB tile of `src` hot
// in L1d cache across all cosets.
static constexpr int L1_TILE_WORDS = 1024; // 8 KiB (well within 48 KiB L1d)

static inline void andnot_popcount_batch_tiled(const CosetSet& an,
                                               const int* __restrict__ c_list,
                                               int nc,
                                               const uint64_t* __restrict__ src,
                                               int W,
                                               int* __restrict__ gains) {
    for (int idx = 0; idx < nc; ++idx) gains[idx] = 0;
    if (W <= L1_TILE_WORDS) {
        for (int idx = 0; idx < nc; ++idx) {
            const uint64_t* a = &an.data[static_cast<size_t>(c_list[idx]) * W];
            gains[idx] = andnot_popcount(a, src, W);
        }
        return;
    }
    for (int t = 0; t < W; t += L1_TILE_WORDS) {
        int len = min(L1_TILE_WORDS, W - t);
        const uint64_t* src_t = src + t;
        for (int idx = 0; idx < nc; ++idx) {
            const uint64_t* a_t = &an.data[static_cast<size_t>(c_list[idx]) * W + t];
            int s = 0;
            for (int i = 0; i < len; ++i) {
                s += __builtin_popcountll(a_t[i] & ~src_t[i]);
            }
            gains[idx] += s;
        }
    }
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    long long max_nodes = 0;
    int brute = 0;
    if (argc >= 2) max_nodes = atoll(argv[1]);
    if (argc >= 3) brute = atoi(argv[2]);

    int M, k;
    if (!(cin >> M >> k)) return 1;
    vector<AnchorSpec> specs(k);
    int spec_lcm = 1;
    for (int i = 0; i < k; ++i) {
        cin >> specs[i].p >> specs[i].e >> specs[i].a >> specs[i].b;
        spec_lcm = lcm_int(spec_lcm, specs[i].e);
    }

    int q_count;
    if (!(cin >> q_count)) return 1;

    vector<pair<int, int>> coords;
    unordered_map<SubgroupKey, CachedSubgroup, SubgroupKeyHash> sg_cache;
    sg_cache.reserve(512);
    size_t cache_bytes = 0;
    constexpr size_t MAX_CACHE_BYTES = 256ULL * 1024ULL * 1024ULL; // 256 MiB cap

    auto build_subgroup = [&](int M_eff, int g1, int a1, int b1, int g2, int a2, int b2,
                              bool use_lattice, const CongHNF& hnf,
                              CachedSubgroup& out) -> int {
        coords.clear();
        if (use_lattice) {
            int d_y = static_cast<int>(hnf.d);
            int d_x = static_cast<int>(hnf.m);
            int s = static_cast<int>(hnf.r);
            int ny = M_eff / d_y;
            int nx = M_eff / d_x;
            coords.reserve(static_cast<size_t>(ny) * nx);
            for (int ky = 0; ky < ny; ++ky) {
                int y = ky * d_y;
                int x0 = static_cast<int>((static_cast<int64_t>(ky) * s) % d_x);
                for (int x = x0; x < M_eff; x += d_x) {
                    coords.emplace_back(x, y);
                }
            }
        } else {
            for (int x = 0; x < M_eff; ++x) {
                for (int y = 0; y < M_eff; ++y) {
                    int v1 = (a1 * x + b1 * y) % g1;
                    if (v1 < 0) v1 += g1;
                    if (v1 != 0) continue;
                    int v2 = (a2 * x + b2 * y) % g2;
                    if (v2 < 0) v2 += g2;
                    if (v2 != 0) continue;
                    coords.emplace_back(x, y);
                }
            }
        }

        int n = static_cast<int>(coords.size());
        if (n == 0) return 3;
        int W_raw = (n + 63) >> 6;
        // Pad W to multiple of 8 uint64s (64 bytes) for clean AVX-512 vectorization
        int W = (W_raw + 7) & ~7;

        out.n = n;
        out.W = W;
        out.full_single = false;
        out.anchors.clear();
        out.anchors.reserve(k);

        for (const auto& sp : specs) {
            int e = sp.e;
            vector<uint64_t> tmp(static_cast<size_t>(e) * W, 0ULL);
            vector<int> counts(e, 0);
            for (int ix = 0; ix < n; ++ix) {
                int c = static_cast<int>((static_cast<int64_t>(sp.a) * coords[ix].first +
                                          static_cast<int64_t>(sp.b) * coords[ix].second) % e);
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
            if (first_sz == n) {
                out.full_single = true;
            }
            CosetSet cs;
            cs.p = sp.p;
            cs.e = e;
            cs.a = mod_pos(sp.a, e);
            cs.b = mod_pos(sp.b, e);
            cs.coset_sz = first_sz;
            cs.n_cosets = static_cast<int>(nonempty.size());
            cs.has_empty = has_empty;
            cs.coset_vals = nonempty;
            cs.data.resize(static_cast<size_t>(cs.n_cosets) * W, 0ULL);
            for (int j = 0; j < cs.n_cosets; ++j) {
                memcpy(&cs.data[static_cast<size_t>(j) * W],
                       &tmp[static_cast<size_t>(nonempty[j]) * W],
                       static_cast<size_t>(W) * sizeof(uint64_t));
            }
            out.anchors.push_back(move(cs));
        }
        return 0;
    };

    CachedSubgroup scratch_sg;
    vector<const CosetSet*> anchors;
    anchors.reserve(k);

    for (int qi = 0; qi < q_count; ++qi) {
        int mode, g1, a1, b1, g2, a2, b2;
        if (!(cin >> mode >> g1 >> a1 >> b1 >> g2 >> a2 >> b2)) return 2;

        // Exact period reduction: all subgroup & anchor congruences are periodic mod M_eff
        int M_eff = lcm_int(spec_lcm, g1);
        M_eff = lcm_int(M_eff, g2);
        if (M_eff <= 0 || M_eff > M || (M % M_eff != 0)) {
            M_eff = M;
        }

        // Exact O(n) Hermite Normal Form (HNF) / CRT subgroup representation
        CongHNF c1 = solve_single_cong(a1, b1, g1);
        CongHNF c2 = solve_single_cong(a2, b2, g2);
        CongHNF hnf = intersect_cong(c1, c2);
        bool use_lattice = (hnf.d >= 1 && hnf.m >= 1 &&
                            hnf.d <= M_eff && hnf.m <= M_eff &&
                            (M_eff % hnf.d == 0) && (M_eff % hnf.m == 0));

        const CachedSubgroup* sg_ptr = nullptr;
        if (use_lattice) {
            SubgroupKey key{M_eff, static_cast<int>(hnf.d), static_cast<int>(hnf.m), static_cast<int>(hnf.r)};
            auto it = sg_cache.find(key);
            if (it != sg_cache.end()) {
                sg_ptr = &it->second;
            } else {
                CachedSubgroup built;
                int rc = build_subgroup(M_eff, g1, a1, b1, g2, a2, b2, true, hnf, built);
                if (rc != 0) {
                    if (rc == 3) cerr << "ERROR: empty subgroup for query " << qi << "\n";
                    return rc;
                }
                size_t bytes = 0;
                for (const auto& cs : built.anchors) bytes += cs.data.size() * sizeof(uint64_t);
                if (cache_bytes + bytes <= MAX_CACHE_BYTES) {
                    cache_bytes += bytes;
                    auto [ins_it, _] = sg_cache.emplace(key, move(built));
                    sg_ptr = &ins_it->second;
                } else {
                    scratch_sg = move(built);
                    sg_ptr = &scratch_sg;
                }
            }
        } else {
            int rc = build_subgroup(M_eff, g1, a1, b1, g2, a2, b2, false, hnf, scratch_sg);
            if (rc != 0) {
                if (rc == 3) cerr << "ERROR: empty subgroup for query " << qi << "\n";
                return rc;
            }
            sg_ptr = &scratch_sg;
        }

        int n = sg_ptr->n;
        int W = sg_ptr->W;

        if (mode == 1 && sg_ptr->full_single) {
            cout << n << " " << n << " 1 0\n";
            continue;
        }

        anchors.clear();
        for (const auto& cs : sg_ptr->anchors) {
            if (mode == 0 && cs.has_empty) continue; // safe lower bound for min
            anchors.push_back(&cs);
        }

        if (anchors.empty()) {
            cout << 0 << " " << n << " 0 0\n";
            continue;
        }

        int na = static_cast<int>(anchors.size());

        // =========================================================================
        // Exact Iterative H-Translation Stabilizer Chain!
        //   At step t with stabilizer subgroup H_t = {(x,y) in H_0 : phi_r(x,y)=0 for r<t},
        //   H_t is generated over Z (mod M_eff) by v1=(d_x, 0) and v2=(s, d_y).
        //   For anchor i, phi_i(H_t) is the cyclic subgroup of Z_{e_i} generated by
        //     g = gcd(e_i, a_i*d_x % e_i, (a_i*s + b_i*d_y) % e_i).
        //   Its orbit size is orb_sz = e_i / g. All non-empty cosets in the same
        //   residue class mod g yield isomorphic subproblems with identical union sizes!
        // =========================================================================
        vector<int> order;
        order.reserve(na);
        vector<vector<int>> allowed_cosets;
        allowed_cosets.reserve(na);

        vector<uint8_t> used(na, 0);
        if (use_lattice) {
            CongHNF cur_h = hnf;
            while (true) {
                int best_i = -1;
                int best_orb = 1;
                int best_g = 1;
                int best_nc = -1;
                int best_e = -1;
                for (int i = 0; i < na; ++i) {
                    if (used[i]) continue;
                    const CosetSet& cs = *anchors[i];
                    int e = cs.e;
                    if (e <= 1 || cs.n_cosets <= 1) continue;
                    int dx_m = mod_pos(cur_h.m, e);
                    int dy_m = mod_pos(cur_h.d, e);
                    int s_m = mod_pos(cur_h.r, e);
                    int im1 = mod_pos(static_cast<int64_t>(cs.a) * dx_m, e);
                    int im2 = mod_pos(static_cast<int64_t>(cs.a) * s_m + static_cast<int64_t>(cs.b) * dy_m, e);
                    int g = gcd_int(e, gcd_int(im1, im2));
                    int orb = e / g;
                    if (orb > best_orb ||
                        (orb == best_orb && orb > 1 &&
                         (cs.n_cosets > best_nc || (cs.n_cosets == best_nc && e > best_e)))) {
                        best_orb = orb;
                        best_i = i;
                        best_g = g;
                        best_nc = cs.n_cosets;
                        best_e = e;
                    }
                }
                if (best_i == -1) break;
                used[best_i] = 1;
                const CosetSet& cs = *anchors[best_i];
                vector<int> reps;
                if (best_g == 1) {
                    reps.push_back(0);
                } else {
                    vector<uint8_t> seen_cls(best_g, 0);
                    for (int j = 0; j < cs.n_cosets; ++j) {
                        int cls = cs.coset_vals[j] % best_g;
                        if (!seen_cls[cls]) {
                            seen_cls[cls] = 1;
                            reps.push_back(j);
                        }
                    }
                }
                order.push_back(best_i);
                allowed_cosets.push_back(move(reps));
                cur_h = intersect_cong(cur_h, solve_single_cong(cs.a, cs.b, cs.e));
            }
        } else {
            // Fallback for non-lattice (never hit for valid congruences)
            int fix_i = 0;
            for (int i = 1; i < na; ++i) {
                if (anchors[i]->n_cosets > anchors[fix_i]->n_cosets) fix_i = i;
            }
            used[fix_i] = 1;
            order.push_back(fix_i);
            allowed_cosets.push_back({0});
        }

        // Remaining anchors (trivial stabilizer action): sort smallest n_cosets first
        vector<int> rem;
        rem.reserve(na);
        for (int i = 0; i < na; ++i) {
            if (!used[i]) rem.push_back(i);
        }
        sort(rem.begin(), rem.end(), [&](int x, int y) {
            if (anchors[x]->n_cosets != anchors[y]->n_cosets)
                return anchors[x]->n_cosets < anchors[y]->n_cosets;
            return anchors[x]->e < anchors[y]->e;
        });
        for (int idx : rem) {
            order.push_back(idx);
            const CosetSet& cs = *anchors[idx];
            vector<int> all(cs.n_cosets);
            iota(all.begin(), all.end(), 0);
            allowed_cosets.push_back(move(all));
        }

        // Fold leading single-representative (forced) anchors directly into `base`
        vector<uint64_t> base(W, 0ULL);
        vector<uint64_t> base_tmp(W, 0ULL);
        int base_pc = 0;
        int start_d = 0;
        while (start_d < na && allowed_cosets[start_d].size() == 1) {
            const CosetSet& cs = *anchors[order[start_d]];
            const uint64_t* cptr = &cs.data[static_cast<size_t>(allowed_cosets[start_d][0]) * W];
            if (start_d == 0) {
                memcpy(base.data(), cptr, static_cast<size_t>(W) * sizeof(uint64_t));
                base_pc = popcount_vec(base.data(), W);
            } else {
                base_pc = or_copy_popcount(base_tmp.data(), base.data(), cptr, W);
                base.swap(base_tmp);
            }
            start_d++;
        }

        int R = na - start_d;
        vector<int> rest(R);
        vector<vector<int>> rest_cosets(R);
        for (int d = 0; d < R; ++d) {
            rest[d] = order[start_d + d];
            rest_cosets[d] = move(allowed_cosets[start_d + d]);
        }

        vector<int> suf_max(R + 1, 0);
        for (int i = R - 1; i >= 0; --i) {
            suf_max[i] = suf_max[i + 1] + anchors[rest[i]]->coset_sz;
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
                const CosetSet& an = *anchors[rest[depth]];
                const auto& clist = rest_cosets[depth];
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                for (int c : clist) {
                    int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                    dfs_brute(depth + 1, npc);
                }
            };
            dfs_brute(0, base_pc);
            cout << best_val << " " << n << " " << visited << " 0\n";
            continue;
        }

        // Valid greedy initial bound (respecting allowed orbit representatives)
        vector<uint64_t> gbuf(W), gnext(W);
        memcpy(gbuf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));
        int gpc = base_pc;
        int max_nc = 1;
        for (int d = 0; d < R; ++d) {
            max_nc = max(max_nc, static_cast<int>(rest_cosets[d].size()));
        }
        vector<int> gains_ws(max_nc);

        for (int d = 0; d < R; ++d) {
            const CosetSet& an = *anchors[rest[d]];
            const auto& clist = rest_cosets[d];
            int nc = static_cast<int>(clist.size());
            andnot_popcount_batch_tiled(an, clist.data(), nc, gbuf.data(), W, gains_ws.data());
            int best_idx = 0;
            int best_gain = gains_ws[0];
            for (int i = 1; i < nc; ++i) {
                if (mode == 0) {
                    if (gains_ws[i] < best_gain) { best_gain = gains_ws[i]; best_idx = i; }
                } else {
                    if (gains_ws[i] > best_gain) { best_gain = gains_ws[i]; best_idx = i; }
                }
            }
            gpc = or_copy_popcount(gnext.data(), gbuf.data(),
                                   &an.data[static_cast<size_t>(clist[best_idx]) * W], W);
            gbuf.swap(gnext);
        }

        // Per-depth ordering workspace to avoid heap allocations in DFS
        vector<vector<pair<int, int>>> ord_ws(R);
        for (int d = 0; d < R; ++d) ord_ws[d].reserve(rest_cosets[d].size());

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
                    const CosetSet& an = *anchors[rest[depth]];
                    int need_rem = best_min - cur_pc;
                    for (int c : rest_cosets[depth]) {
                        int g = andnot_popcount_lt(&an.data[static_cast<size_t>(c) * W], src, W, need_rem);
                        if (g < need_rem) {
                            best_min = cur_pc + g;
                            need_rem = g;
                            visited++;
                        }
                    }
                    return;
                }

                // Exact lower-bound lookahead: for each remaining anchor k,
                // if min_c |C_{k,c} \ S| >= best_min - cur_pc, prune!
                int need_rem = best_min - cur_pc;
                if (R - depth <= 8) {
                    for (int k = depth + 1; k < R; ++k) {
                        const CosetSet& ak = *anchors[rest[k]];
                        int min_g = ak.coset_sz + 1;
                        for (int c : rest_cosets[k]) {
                            int lim = min(min_g, need_rem);
                            int g = andnot_popcount_lt(&ak.data[static_cast<size_t>(c) * W], src, W, lim);
                            if (g < min_g) {
                                min_g = g;
                                if (min_g < need_rem) break;
                            }
                        }
                        if (min_g >= need_rem) return;
                    }
                }

                const CosetSet& an = *anchors[rest[depth]];
                const auto& clist = rest_cosets[depth];
                int nc = static_cast<int>(clist.size());
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                if (depth <= 4 && nc >= 2) {
                    andnot_popcount_batch_tiled(an, clist.data(), nc, src, W, gains_ws.data());
                    auto& ord = ord_ws[depth];
                    ord.clear();
                    for (int i = 0; i < nc; ++i) {
                        if (cur_pc + gains_ws[i] < best_min) {
                            ord.emplace_back(gains_ws[i], clist[i]);
                        }
                    }
                    sort(ord.begin(), ord.end());
                    for (const auto& gc : ord) {
                        if (cur_pc + gc.first >= best_min) break;
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                        dfs_min(depth + 1, npc);
                        if (timed_out) return;
                    }
                } else {
                    for (int c : clist) {
                        int g = andnot_popcount_lt(&an.data[static_cast<size_t>(c) * W], src, W, best_min - cur_pc);
                        if (cur_pc + g < best_min) {
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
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
                    const CosetSet& an = *anchors[rest[depth]];
                    for (int c : rest_cosets[depth]) {
                        int npc = cur_pc + andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (npc > best_max) {
                            best_max = npc;
                            visited++;
                            if (best_max == n) return;
                        }
                    }
                    return;
                }

                int need_gain = (best_max - cur_pc) + 1;
                if (R - depth <= 10) {
                    int checked_ub = 0;
                    for (int k = depth; k < R; ++k) {
                        const CosetSet& ak = *anchors[rest[k]];
                        int max_g = 0;
                        int rem_after_k = suf_max[k + 1];
                        for (int c : rest_cosets[k]) {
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

                const CosetSet& an = *anchors[rest[depth]];
                const auto& clist = rest_cosets[depth];
                int nc = static_cast<int>(clist.size());
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                int rem_after = suf_max[depth + 1];
                if (depth <= 4 && nc >= 2) {
                    andnot_popcount_batch_tiled(an, clist.data(), nc, src, W, gains_ws.data());
                    auto& ord = ord_ws[depth];
                    ord.clear();
                    for (int i = 0; i < nc; ++i) {
                        if (cur_pc + gains_ws[i] + rem_after > best_max) {
                            ord.emplace_back(gains_ws[i], clist[i]);
                        }
                    }
                    sort(ord.begin(), ord.end(), greater<pair<int, int>>());
                    for (const auto& gc : ord) {
                        if (cur_pc + gc.first + rem_after <= best_max) break;
                        int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(gc.second) * W], W);
                        dfs_max(depth + 1, npc);
                        if (best_max == n || timed_out) return;
                    }
                } else {
                    for (int c : clist) {
                        int g = andnot_popcount(&an.data[static_cast<size_t>(c) * W], src, W);
                        if (cur_pc + g + rem_after > best_max) {
                            int npc = or_copy_popcount(dst, src, &an.data[static_cast<size_t>(c) * W], W);
                            dfs_max(depth + 1, npc);
                            if (best_max == n || timed_out) return;
                        }
                    }
                }
            };
            dfs_max(0, base_pc);
            cout << best_max << " " << n << " " << visited << " " << (timed_out ? 1 : 0) << "\n";
        }
    }
    return 0;
}
