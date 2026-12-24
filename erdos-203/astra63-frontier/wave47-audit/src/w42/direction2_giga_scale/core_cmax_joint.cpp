#include <algorithm>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace std;

// Wave 42 Specialist W42-S7:
// Upgraded exact bitset branch-and-bound engine supporting M_1 = 180 (W<=507)
// and M_1 = 360 (W<=2025), arbitrary additive subgroups H <= (Z/MZ)^2,
// optimal jointly-surjective pair fixing, greedy initial valid bound,
// and exact suffix-max / popcount branch-and-bound pruning.

struct AnchorSpec {
    int p, e, a, b;
};

struct CosetSet {
    int p, e;
    int coset_sz;           // uniform size of each nonempty coset
    int n_cosets;           // number of nonempty cosets
    vector<uint64_t> data;  // flattened: n_cosets * W words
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

static inline int or_popcount_only(const uint64_t* a, const uint64_t* b, int W) {
    int s = 0;
    for (int i = 0; i < W; ++i) {
        s += __builtin_popcountll(a[i] | b[i]);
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

    long long max_nodes = 0; // 0 = unlimited (exact)
    if (argc >= 2) max_nodes = atoll(argv[1]);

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

        // Valid greedy initial bound to maximize immediate branch-and-bound pruning
        vector<uint64_t> gbuf(W), gnext(W);
        memcpy(gbuf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));
        int gpc = base_pc;
        for (int d = 0; d < R; ++d) {
            const CosetSet& an = anchors[rest[d]];
            int best_c = 0;
            int best_c_pc = (mode == 0) ? n + 1 : -1;
            for (int c = 0; c < an.n_cosets; ++c) {
                int pc = or_popcount_only(gbuf.data(), &an.data[static_cast<size_t>(c) * W], W);
                if (mode == 0) {
                    if (pc < best_c_pc) { best_c_pc = pc; best_c = c; }
                } else {
                    if (pc > best_c_pc) { best_c_pc = pc; best_c = c; }
                }
            }
            gpc = or_copy_popcount(gnext.data(), gbuf.data(), &an.data[static_cast<size_t>(best_c) * W], W);
            gbuf.swap(gnext);
        }

        vector<uint64_t> stack_buf(static_cast<size_t>(R + 1) * W, 0ULL);
        memcpy(stack_buf.data(), base.data(), static_cast<size_t>(W) * sizeof(uint64_t));

        long long visited = 0;
        long long nodes = 0;
        bool timed_out = false;

        if (mode == 0) {
            int best_min = gpc;
            function<void(int, int)> dfs_min = [&](int depth, int cur_pc) {
                if (timed_out) return;
                nodes++;
                if (max_nodes > 0 && nodes > max_nodes) { timed_out = true; return; }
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
                    if (timed_out) return;
                }
            };
            dfs_min(0, base_pc);
            cout << best_min << " " << n << " " << visited << " " << (timed_out ? 1 : 0) << "\n";
        } else {
            int best_max = gpc;
            function<void(int, int)> dfs_max = [&](int depth, int cur_pc) {
                if (timed_out) return;
                nodes++;
                if (max_nodes > 0 && nodes > max_nodes) { timed_out = true; return; }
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
                    if (best_max == n || timed_out) return;
                }
            };
            dfs_max(0, base_pc);
            cout << best_max << " " << n << " " << visited << " " << (timed_out ? 1 : 0) << "\n";
        }
    }
    return 0;
}
