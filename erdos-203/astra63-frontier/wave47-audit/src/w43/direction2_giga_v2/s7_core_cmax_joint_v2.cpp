#include <algorithm>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace std;

// Wave 43 Specialist W43-S7:
// core_cmax_joint_v2.cpp — Exact bitset branch-and-bound engine with:
//   1. Optimal jointly-surjective pair fixing by H-translation symmetry.
//   2. Exact 1-step submodular lookahead bounds:
//      - mode=max: ub = cur_pc + sum_{k>=d} max_c popcount(an[k][c] & ~cur)
//      - mode=min: lb = cur_pc + max_{k>=d} min_c popcount(an[k][c] & ~cur)
//      - Plus immediate leaf elimination at depth == R - 1.
//   3. Dynamic coset value ordering (ascending gain for min, descending for max).
//   4. Fast andnot_popcount (read-only, no buffer copy needed for bound checks).
//   5. Optional unpruned mode (flag brute=1) for exact differential fuzzing.
//
// CLI: ./core_cmax_joint_v2 [max_nodes] [brute]
//   max_nodes = 0 => unlimited (exact)
//   brute = 1     => disable ALL pruning (unpruned exact enumeration for fuzzing)

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int coset_sz;
    int n_cosets;
    vector<uint64_t> data; // n_cosets * W words
};

static inline int popcount_vec(const uint64_t* v, int W) {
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
    // popcount(a & ~b) — number of bits set in a that are NOT yet set in b
    int s = 0;
    for (int i = 0; i < W; ++i) {
        s += __builtin_popcountll(a[i] & ~b[i]);
    }
    return s;
}

static inline bool intersects(const uint64_t* a, const uint64_t* b, int W) {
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

    int M, k;
    if (!(cin >> M >> k)) return 1;
    vector<AnchorSpec> specs(k);
    for (int i = 0; i < k; ++i) {
        cin >> specs[i].p >> specs[i].e >> specs[i].a >> specs[i].b;
    }

    int q_count;
    if (!(cin >> q_count)) return 1;

    vector<pair<int, int>> coords;
    coords.reserve(static_cast<size_t>(M) * M);

    for (int qi = 0; qi < q_count; ++qi) {
        int mode, g1, a1, b1, g2, a2, b2;
        if (!(cin >> mode >> g1 >> a1 >> b1 >> g2 >> a2 >> b2)) return 2;

        coords.clear();
        for (int x = 0; x < M; ++x) {
            for (int y = 0; y < M; ++y) {
                int v1 = (a1 * x + b1 * y) % g1;
                if (v1 < 0) v1 += g1;
                if (v1 != 0) continue;
                int v2 = (a2 * x + b2 * y) % g2;
                if (v2 < 0) v2 += g2;
                if (v2 != 0) continue;
                coords.emplace_back(x, y);
            }
        }
        int n = static_cast<int>(coords.size());
        if (n == 0) {
            cerr << "ERROR: empty subgroup for query " << qi << "\n";
            return 3;
        }
        int W = (n + 63) >> 6;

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

                // Exact admissible lower bound: for every remaining anchor k >= depth,
                // any completion must add at least min_c popcount(an[k][c] & ~src).
                // Trigger lookahead only when close enough to R to pay off (or always when R - depth <= 3).
                int need_rem = best_min - cur_pc; // strictly less than need_rem required to improve
                if (R - depth <= 4) {
                    for (int k = depth + 1; k < R; ++k) {
                        const CosetSet& ak = anchors[rest[k]];
                        int min_g = ak.coset_sz + 1;
                        for (int c = 0; c < ak.n_cosets; ++c) {
                            int g = andnot_popcount(&ak.data[static_cast<size_t>(c) * W], src, W);
                            if (g < min_g) {
                                min_g = g;
                                if (min_g < need_rem) break; // cannot prune on this anchor
                            }
                        }
                        if (min_g >= need_rem) return;
                    }
                }

                const CosetSet& an = anchors[rest[depth]];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                if (depth <= 2) {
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

                // Exact admissible submodular upper bound:
                // popcount(src U U_{k>=depth} an[k][c_k]) <= cur_pc + sum_{k>=depth} max_c popcount(an[k][c] & ~src)
                // Compute for k = depth..R-1 with early exit if already > best_max.
                // Always run when depth >= 1 (or when R - depth <= 5) for massive pruning!
                int need_gain = (best_max - cur_pc) + 1; // must gain >= need_gain to strictly improve
                int sum_ub = 0;
                // Track remaining naive suf_max so we can skip checking remaining anchors once impossible to prune
                int use_la = (R - depth <= 5) ? 1 : 0;
                if (use_la) {
                    for (int k = depth; k < R; ++k) {
                        const CosetSet& ak = anchors[rest[k]];
                        int max_g = 0;
                        for (int c = 0; c < ak.n_cosets; ++c) {
                            int g = andnot_popcount(&ak.data[static_cast<size_t>(c) * W], src, W);
                            if (g > max_g) {
                                max_g = g;
                                if (sum_ub + max_g >= need_gain) break;
                            }
                        }
                        sum_ub += max_g;
                        if (sum_ub >= need_gain) break;
                    }
                    if (sum_ub < need_gain) return;
                }

                const CosetSet& an = anchors[rest[depth]];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                if (depth <= 2) {
                    auto& ord = ord_ws[depth];
                    ord.clear();
                    int rem_after = suf_max[depth + 1];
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
                    int rem_after = suf_max[depth + 1];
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
    }
    return 0;
}
