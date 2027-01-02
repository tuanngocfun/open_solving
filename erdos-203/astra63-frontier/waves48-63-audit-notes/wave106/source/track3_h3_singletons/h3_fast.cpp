#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;

static inline int mod_inv(int a, int q) {
    int t = 0, nt = 1, r = q, nr = a;
    while (nr != 0) {
        int quot = r / nr;
        int tmp = t - quot * nt; t = nt; nt = tmp;
        tmp = r - quot * nr; r = nr; nr = tmp;
    }
    return t < 0 ? t + q : t;
}

static inline int mod_pow_neg(int x, int q) {
    return x == 0 ? 0 : q - x;
}

// Canonical (a, b) with 1 <= a < b <= q-1 for {0, a, b} under x -> x + c and x -> -x + c
static inline pair<int,int> canon3(int a, int b, int q, int &mult) {
    // Three elements 0, a, b. Six ordered pairs (d1, d2) from translations & reflections:
    int vals[6][2];
    int e[3] = {0, a, b};
    int idx = 0;
    for (int i = 0; i < 3; i++) {
        // translate so e[i] -> 0
        int x1 = (e[(i+1)%3] - e[i] + q) % q;
        int x2 = (e[(i+2)%3] - e[i] + q) % q;
        if (x1 > x2) swap(x1, x2);
        vals[idx][0] = x1; vals[idx][1] = x2; idx++;
        // negate and translate
        int y1 = q - x2, y2 = q - x1;
        vals[idx][0] = y1; vals[idx][1] = y2; idx++;
    }
    int best0 = vals[0][0], best1 = vals[0][1];
    for (int i = 1; i < 6; i++) {
        if (vals[i][0] < best0 || (vals[i][0] == best0 && vals[i][1] < best1)) {
            best0 = vals[i][0]; best1 = vals[i][1];
        }
    }
    // Count distinct translations (always 3 since q>=5 prime)
    // Check if 3-AP: (a+b)%q == 0 || (2*a)%q == b || (2*b)%q == a
    bool is_ap = ((a + b) == q) || ((2 * a) % q == b) || ((2 * b) % q == a);
    mult = is_ap ? 3 : 6;
    return {best0, best1};
}

// Fast Hopcroft-Karp for small q (<= 256)
struct HK {
    int q;
    int adj[256][3];
    int pairU[256], pairV[256], dist[256], que[256];

    inline bool bfs() {
        int qh = 0, qt = 0;
        bool found = false;
        for (int u = 0; u < q; u++) {
            if (pairU[u] == -1) {
                dist[u] = 0;
                que[qt++] = u;
            } else {
                dist[u] = -1;
            }
        }
        while (qh < qt) {
            int u = que[qh++];
            int du = dist[u];
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i];
                if (v < 0) continue;
                int pv = pairV[v];
                if (pv == -1) {
                    found = true;
                } else if (dist[pv] == -1) {
                    dist[pv] = du + 1;
                    que[qt++] = pv;
                }
            }
        }
        return found;
    }

    inline bool dfs(int u) {
        for (int i = 0; i < 3; i++) {
            int v = adj[u][i];
            if (v < 0) continue;
            int pv = pairV[v];
            if (pv == -1 || (dist[pv] == dist[u] + 1 && dfs(pv))) {
                pairU[u] = v;
                pairV[v] = u;
                return true;
            }
        }
        dist[u] = -1;
        return false;
    }

    int max_matching(int qq) {
        q = qq;
        for (int i = 0; i < q; i++) { pairU[i] = -1; pairV[i] = -1; }
        int matching = 0;
        // Fast greedy initial matching
        for (int u = 0; u < q; u++) {
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i];
                if (v >= 0 && pairV[v] == -1) {
                    pairU[u] = v; pairV[v] = u; matching++; break;
                }
            }
        }
        while (matching < q && bfs()) {
            for (int u = 0; u < q; u++) {
                if (pairU[u] == -1 && dfs(u)) {
                    matching++;
                }
            }
        }
        return matching;
    }
};

// Note: each left vertex z has AT MOST 3 neighbors in right side:
// For each x in A = {0, a, b}, y = (z - x) mod q. If y != 0 and y != 1, neighbor is (x + m*y) mod q = (m*z + (1-m)*x) mod q.
static void run_prime(int q) {
    auto t0 = chrono::steady_clock::now();
    // Collect unique canonical (a, b) orbits of A
    struct Orbit { int a, b, mult; };
    vector<Orbit> orbits;
    for (int a = 1; a < q; a++) {
        for (int b = a + 1; b < q; b++) {
            int mult = 0;
            auto c = canon3(a, b, q, mult);
            if (c.first == a && c.second == b) {
                orbits.push_back({a, b, mult});
            }
        }
    }
    long long expected_norm_A = 1LL * (q - 1) * (q - 2) / 2;
    long long sum_mult = 0;
    for (auto &o : orbits) sum_mult += o.mult;
    if (sum_mult != expected_norm_A) {
        cerr << "Orbit mismatch at q=" << q << ": " << sum_mult << " != " << expected_norm_A << "\n";
        exit(1);
    }

    long long total_norm = 0;
    long long total_orbits_checked = 0;
    long long deficit_norm = 0;
    vector<pair<int,int>> deficit_slopes; // (m, norm_count)

    HK hk;
    for (int m = 2; m < q; m++) {
        int minv = mod_inv(m, q);
        if (m > minv) continue; // covered by slope inversion symmetry
        int sym_m = (m == minv) ? 1 : 2;
        long long m_deficit_norm = 0;
        int c1 = (1 - m + q) % q;
        for (auto &o : orbits) {
            int A[3] = {0, o.a, o.b};
            // Shifts for x in A: s[i] = (1-m)*x mod q
            int s[3] = {0, (c1 * o.a) % q, (c1 * o.b) % q};
            // Initialize adj to -1
            for (int z = 0; z < q; z++) {
                hk.adj[z][0] = hk.adj[z][1] = hk.adj[z][2] = -1;
            }
            for (int i = 0; i < 3; i++) {
                int x = A[i];
                int sx = s[i];
                for (int y = 2; y < q; y++) {
                    int z = x + y;
                    if (z >= q) z -= q;
                    int w = (m * z + sx) % q;
                    hk.adj[z][i] = w;
                }
            }
            int k = hk.max_matching(q);
            total_orbits_checked++;
            total_norm += 1LL * o.mult * sym_m;
            if (k < q) {
                m_deficit_norm += o.mult;
                if (k < q - 1) {
                    cout << "ALERT deficit>1 at q=" << q << " m=" << m
                         << " A=(0," << o.a << "," << o.b << ") k=" << k << "\n";
                }
            }
        }
        if (m_deficit_norm > 0) {
            deficit_slopes.push_back({m, (int)m_deficit_norm});
            deficit_norm += m_deficit_norm;
            if (sym_m == 2) {
                deficit_slopes.push_back({minv, (int)m_deficit_norm});
                deficit_norm += m_deficit_norm;
            }
        }
    }
    sort(deficit_slopes.begin(), deficit_slopes.end());
    double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "q=" << q << " norm=" << total_norm << " orbits_checked=" << total_orbits_checked
         << " deficit_norm=" << deficit_norm << " slopes=[";
    for (size_t i = 0; i < deficit_slopes.size(); i++) {
        if (i) cout << ",";
        cout << deficit_slopes[i].first << ":" << deficit_slopes[i].second;
    }
    cout << "] secs=" << secs << "\n" << flush;
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        run_prime(atoi(argv[i]));
    }
    return 0;
}
