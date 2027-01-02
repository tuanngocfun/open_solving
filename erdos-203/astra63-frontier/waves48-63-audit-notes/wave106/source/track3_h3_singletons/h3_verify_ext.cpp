#include <algorithm>
#include <chrono>
#include <iostream>
#include <vector>
#include <cmath>
#include <numeric>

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

static inline pair<int,int> canon3(int a, int b, int q, int &mult) {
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
    bool is_ap = ((a + b) == q) || ((2 * a) % q == b) || ((2 * b) % q == a);
    mult = is_ap ? 3 : 6;
    return {best0, best1};
}

struct HK {
    int q;
    int adj[300][3];
    int pairU[300], pairV[300], dist[300], que[300];

    inline bool bfs() {
        int qh = 0, qt = 0;
        bool found = false;
        for (int u = 0; u < q; u++) {
            if (pairU[u] == -1) { dist[u] = 0; que[qt++] = u; }
            else dist[u] = -1;
        }
        while (qh < qt) {
            int u = que[qh++];
            int du = dist[u];
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i];
                if (v < 0) continue;
                int pv = pairV[v];
                if (pv == -1) found = true;
                else if (dist[pv] == -1) { dist[pv] = du + 1; que[qt++] = pv; }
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
                pairU[u] = v; pairV[v] = u; return true;
            }
        }
        dist[u] = -1;
        return false;
    }

    int max_matching(int qq) {
        q = qq;
        for (int i = 0; i < q; i++) { pairU[i] = -1; pairV[i] = -1; }
        int matching = 0;
        for (int u = 0; u < q; u++) {
            for (int i = 0; i < 3; i++) {
                int v = adj[u][i];
                if (v >= 0 && pairV[v] == -1) { pairU[u] = v; pairV[v] = u; matching++; break; }
            }
        }
        while (matching < q && bfs()) {
            for (int u = 0; u < q; u++)
                if (pairU[u] == -1 && dfs(u)) matching++;
        }
        return matching;
    }
};

static bool is_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d * d <= n; d++) if (n % d == 0) return false;
    return true;
}

int main() {
    auto tall0 = chrono::steady_clock::now();
    long long cum_norm = 0, cum_orbits = 0, cum_def = 0;
    int prime_cnt = 0;
    HK hk;
    for (int q = 137; q <= 199; q++) {
        if (!is_prime(q)) continue;
        auto t0 = chrono::steady_clock::now();
        struct Orbit { int a, b, mult; };
        vector<Orbit> orbits;
        for (int a = 1; a < q; a++)
            for (int b = a + 1; b < q; b++) {
                int mult = 0;
                auto c = canon3(a, b, q, mult);
                if (c.first == a && c.second == b) orbits.push_back({a, b, mult});
            }
        long long total_norm = 0, total_orbits = 0, def_norm = 0;
        vector<pair<int,int>> dslopes;
        int m32 = (3 * mod_inv(2, q)) % q;
        int m23 = (2 * mod_inv(3, q)) % q;
        for (int m = 2; m < q; m++) {
            int minv = mod_inv(m, q);
            if (m > minv) continue;
            int sym_m = (m == minv) ? 1 : 2;
            int c1 = (1 - m + q) % q;
            long long m_def = 0;
            for (auto &o : orbits) {
                int A[3] = {0, o.a, o.b};
                int s[3] = {0, (c1 * o.a) % q, (c1 * o.b) % q};
                for (int z = 0; z < q; z++) hk.adj[z][0] = hk.adj[z][1] = hk.adj[z][2] = -1;
                for (int i = 0; i < 3; i++) {
                    int x = A[i], sx = s[i];
                    for (int y = 2; y < q; y++) {
                        int z = x + y; if (z >= q) z -= q;
                        hk.adj[z][i] = (m * z + sx) % q;
                    }
                }
                int k = hk.max_matching(q);
                total_orbits++;
                total_norm += 1LL * o.mult * sym_m;
                if (k < q) {
                    m_def += o.mult;
                    if (k < q - 1 || (m != m32 && m != m23)) {
                        cout << "UNEXPECTED HIT q=" << q << " m=" << m << " A=(0," << o.a << "," << o.b << ") k=" << k << "\n";
                    }
                }
            }
            if (m_def > 0) {
                dslopes.push_back({m, (int)m_def});
                def_norm += m_def;
                if (sym_m == 2) { dslopes.push_back({minv, (int)m_def}); def_norm += m_def; }
            }
        }
        sort(dslopes.begin(), dslopes.end());
        double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cum_norm += total_norm; cum_orbits += total_orbits; cum_def += def_norm; prime_cnt++;
        cout << "q=" << q << " norm=" << total_norm << " orbits=" << total_orbits
             << " def=" << def_norm << " slopes=[";
        for (size_t i = 0; i < dslopes.size(); i++) { if (i) cout << ","; cout << dslopes[i].first << ":" << dslopes[i].second; }
        cout << "] secs=" << secs << "\n" << flush;
    }
    double tot_secs = chrono::duration<double>(chrono::steady_clock::now() - tall0).count();
    cout << "RANGE 137..199: primes=" << prime_cnt << " norm=" << cum_norm
         << " orbits=" << cum_orbits << " def=" << cum_def << " total_secs=" << tot_secs << "\n";
    return 0;
}
