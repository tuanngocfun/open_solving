#include <algorithm>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace std;

// Exact bitset branch-and-bound engine for union min/max density of core C_1
// on arbitrary additive subgroups H <= (Z/MZ)^2 (supports M up to 360 if needed,
// uses dynamic word count W = (|H| + 63) / 64 for maximum cache locality).

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int coset_sz;           // uniform size of each nonempty coset
    int n_cosets;           // number of nonempty cosets
    vector<uint64_t> data;  // flattened: n_cosets * W words
};

struct QueryResult {
    int num;
    int den;
    long long visited;
};

static inline int popcount_vec(const uint64_t* v, int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) s += __builtin_popcountll(v[i]);
    return s;
}

static inline int or_copy_popcount(uint64_t* dst, const uint64_t* a, const uint64_t* b, int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) {
        uint64_t x = a[i] | b[i];
        dst[i] = x;
        s += __builtin_popcountll(x);
    }
    return s;
}

static inline bool intersects(const uint64_t* a, const uint64_t* b, int W) {
    for (int i = 0; i < W; ++i) {
        if (a[i] & b[i]) return true;
    }
    return false;
}

static inline void or_copy(uint64_t* dst, const uint64_t* a, const uint64_t* b, int W) {
    for (int i = 0; i < W; ++i) dst[i] = a[i] | b[i];
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int M, k;
    if (!(cin >> M >> k)) return 1;
    vector<AnchorSpec> specs(k);
    for (int i = 0; i < k; ++i) {
        cin >> specs[i].p >> specs[i].e >> specs[i].a >> specs[i].b;
    }

    int q_count;
    if (!(cin >> q_count)) return 1;

    vector<pair<int, int>> coords;
    coords.reserve(M * M);

    for (int qi = 0; qi < q_count; ++qi) {
        int mode, g1, a1, b1, g2, a2, b2;
        if (!(cin >> mode >> g1 >> a1 >> b1 >> g2 >> a2 >> b2)) return 2;

        // Build subgroup H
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

        // Build coset bitsets on H for each anchor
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
            // Collect nonempty cosets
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
                // min mode: discard non-surjective anchors (safe lower bound)
                if (has_empty) continue;
            } else {
                // max mode: if a single coset covers all of H, return 1 immediately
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
                const uint64_t* src = &tmp[static_cast<size_t>(nonempty[j]) * W];
                uint64_t* dst = &cs.data[static_cast<size_t>(j) * W];
                memcpy(dst, src, static_cast<size_t>(W) * sizeof(uint64_t));
            }
            anchors.push_back(move(cs));
        }

        if (mode == 1 && full_single) {
            cout << n << " " << n << " 1\n";
            continue;
        }
        if (anchors.empty()) {
            cout << 0 << " " << n << " 0\n";
            continue;
        }

        // Choose the pair (fix_i, fix_j) with LARGEST product n_cosets[i] * n_cosets[j]
        // such that every nonempty coset of j intersects nonempty coset 0 of i.
        // Because H is an additive subgroup and each anchor is a linear character on H,
        // non-empty fibers are cosets of ker(chi_i|_H), so intersection <=> joint surjectivity
        // onto im(chi_i|_H) x im(chi_j|_H), making translation-fixing BOTH (0, 0) 100% exact.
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
        // Order remaining anchors by smallest n_cosets (largest coset size) first
        // so popcount grows fastest at shallow depth, maximizing branch-and-bound pruning.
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

        long long visited = 0;
        if (mode == 0) {
            int best_min = n;
            // Quick greedy upper bound for best_min? Actually first DFS leaf sets it fast.
            function<void(int, int)> dfs_min = [&](int depth, int cur_pc) {
                if (cur_pc >= best_min) return;
                if (depth == R) {
                    best_min = cur_pc;
                    visited++;
                    return;
                }
                const CosetSet& an = anchors[rest[depth]];
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                for (int c = 0; c < an.n_cosets; ++c) {
                    const uint64_t* cm = &an.data[static_cast<size_t>(c) * W];
                    int next_pc = or_copy_popcount(dst, src, cm, W);
                    dfs_min(depth + 1, next_pc);
                }
            };
            dfs_min(0, base_pc);
            cout << best_min << " " << n << " " << visited << "\n";
        } else {
            int best_max = base_pc;
            function<void(int, int)> dfs_max = [&](int depth, int cur_pc) {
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
                const CosetSet& an = anchors[rest[depth]];
                const uint64_t* src = &stack_buf[static_cast<size_t>(depth) * W];
                uint64_t* dst = &stack_buf[static_cast<size_t>(depth + 1) * W];
                for (int c = 0; c < an.n_cosets; ++c) {
                    const uint64_t* cm = &an.data[static_cast<size_t>(c) * W];
                    int next_pc = or_copy_popcount(dst, src, cm, W);
                    dfs_max(depth + 1, next_pc);
                    if (best_max == n) return;
                }
            };
            dfs_max(0, base_pc);
            cout << best_max << " " << n << " " << visited << "\n";
        }
    }
    return 0;
}
