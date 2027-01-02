#include <array>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <vector>
#include <utility>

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

static inline bool is_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d * d <= n; d++) if (n % d == 0) return false;
    return true;
}

struct HK {
    int q;
    vector<array<int,3>> adj;
    vector<int> pairU, pairV, dist, que;
    void init(int qq) {
        q = qq;
        adj.resize(q);
        pairU.resize(q); pairV.resize(q); dist.resize(q); que.resize(q);
    }
    inline bool bfs() {
        int qh = 0, qt = 0; bool found = false;
        for (int u = 0; u < q; u++) {
            if (pairU[u] == -1) { dist[u] = 0; que[qt++] = u; }
            else dist[u] = -1;
        }
        while (qh < qt) {
            int u = que[qh++], du = dist[u];
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i]; if (v < 0) continue;
                int pv = pairV[v];
                if (pv == -1) found = true;
                else if (dist[pv] == -1) { dist[pv] = du + 1; que[qt++] = pv; }
            }
        }
        return found;
    }
    inline bool dfs(int u) {
        for (int i = 0; i < 3; i++) {
            int v = adj[u][i]; if (v < 0) continue;
            int pv = pairV[v];
            if (pv == -1 || (dist[pv] == dist[u] + 1 && dfs(pv))) {
                pairU[u] = v; pairV[v] = u; return true;
            }
        }
        dist[u] = -1;
        return false;
    }
    int max_matching() {
        fill(pairU.begin(), pairU.end(), -1);
        fill(pairV.begin(), pairV.end(), -1);
        int matching = 0;
        for (int u = 0; u < q; u++) {
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i];
                if (v >= 0 && pairV[v] == -1) { pairU[u] = v; pairV[v] = u; matching++; break; }
            }
        }
        while (matching < q && bfs())
            for (int u = 0; u < q; u++)
                if (pairU[u] == -1 && dfs(u)) matching++;
        return matching;
    }
};

static inline pair<int,int> canon3(int a, int b, int q) {
    int e[3] = {0, a, b};
    int best0 = q, best1 = q;
    for (int i = 0; i < 3; i++) {
        int x1 = (e[(i+1)%3] - e[i] + q) % q;
        int x2 = (e[(i+2)%3] - e[i] + q) % q;
        if (x1 > x2) swap(x1, x2);
        if (x1 < best0 || (x1 == best0 && x2 < best1)) { best0 = x1; best1 = x2; }
        int y1 = q - x2, y2 = q - x1;
        if (y1 < best0 || (y1 == best0 && y2 < best1)) { best0 = y1; best1 = y2; }
    }
    return {best0, best1};
}

int main() {
    vector<pair<int,int>> rats = {
        {4,3},{5,3},{5,2},{5,4},{7,3},{7,2},{7,4},{7,5},{8,3},{8,5},{2,1},{3,1},{4,1},{-1,1}
    };
    int max_q = 499;
    long long tests = 0, hits = 0;
    long long bal_tests = 0, bal_hits = 0;
    HK hk;
    for (int q = 7; q <= max_q; q++) {
        if (!is_prime(q)) continue;
        hk.init(q);
        // Build unique canonical A-orbits
        vector<pair<int,int>> orbits;
        for (int a = 1; a < q; a++)
            for (int b = a + 1; b < q; b++) {
                auto c = canon3(a, b, q);
                if (c.first == a && c.second == b) orbits.push_back({a, b});
            }
        vector<int> m_list;
        // Rational slopes u/v (only one of m, 1/m needed because inversion preserves deficit)
        for (auto [u, v] : rats) {
            int uu = (u % q + q) % q;
            int vv = (v % q + q) % q;
            if (uu == 0 || vv == 0) continue;
            int m = (uu * mod_inv(vv, q)) % q;
            if (m <= 1) continue;
            int m32 = (3 * mod_inv(2, q)) % q;
            int m23 = (2 * mod_inv(3, q)) % q;
            if (m == m32 || m == m23) continue;
            m_list.push_back(m);
        }
        // Also test roots of balanced quadratic 3m^2+2m+3=0 (for q = 1,3 mod 8)
        vector<int> bal_m;
        if (q % 8 == 1 || q % 8 == 3) {
            for (int m = 2; m < q; m++) {
                if ((3LL * m * m + 2LL * m + 3LL) % q == 0) bal_m.push_back(m);
            }
        }
        sort(m_list.begin(), m_list.end());
        m_list.erase(unique(m_list.begin(), m_list.end()), m_list.end());
        for (int m : m_list) {
            int c1 = (1 - m + q) % q;
            for (auto [a, b] : orbits) {
                int A[3] = {0, a, b};
                int s[3] = {0, (c1 * a) % q, (c1 * b) % q};
                for (int z = 0; z < q; z++) hk.adj[z] = {-1,-1,-1};
                for (int i = 0; i < 3; i++) {
                    int x = A[i], sx = s[i];
                    for (int y = 2; y < q; y++) {
                        int z = x + y; if (z >= q) z -= q;
                        hk.adj[z][i] = (m * z + sx) % q;
                    }
                }
                int k = hk.max_matching();
                tests++;
                if (k < q) {
                    hits++;
                    cout << "HIT rational q=" << q << " m=" << m << " A=(0," << a << "," << b << ") k=" << k << "\n";
                }
            }
        }
        for (int m : bal_m) {
            int c1 = (1 - m + q) % q;
            for (auto [a, b] : orbits) {
                int A[3] = {0, a, b};
                int s[3] = {0, (c1 * a) % q, (c1 * b) % q};
                for (int z = 0; z < q; z++) hk.adj[z] = {-1,-1,-1};
                for (int i = 0; i < 3; i++) {
                    int x = A[i], sx = s[i];
                    for (int y = 2; y < q; y++) {
                        int z = x + y; if (z >= q) z -= q;
                        hk.adj[z][i] = (m * z + sx) % q;
                    }
                }
                int k = hk.max_matching();
                bal_tests++;
                if (k < q) {
                    bal_hits++;
                    cout << "HIT balanced q=" << q << " m=" << m << " A=(0," << a << "," << b << ") k=" << k << "\n";
                }
            }
        }
    }
    cout << "RATIONAL SLOPE PROBE (q<=499): tests=" << tests << " hits=" << hits << "\n";
    cout << "BALANCED QUADRATIC ROOTS PROBE (q<=499, q=1,3 mod 8): tests=" << bal_tests << " hits=" << bal_hits << "\n";
    return 0;
}
