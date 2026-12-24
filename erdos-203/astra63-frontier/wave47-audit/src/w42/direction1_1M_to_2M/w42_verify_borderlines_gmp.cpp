#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 2000000;
static constexpr int PMAX = 4000000;
static constexpr int D_CUT = 40000;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static inline uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static uint64_t mult_order(uint64_t base, uint64_t p, const vector<pair<uint64_t,int>>& fac) {
    uint64_t e = p - 1;
    for (auto [q, c] : fac) while (e % q == 0 && powmod(base, e / q, p) == 1) e /= q;
    return e;
}
static void strip_mpz(mpz_class& n, const mpz_class& b) {
    mpz_class g;
    while (true) {
        mpz_gcd(g.get_mpz_t(), n.get_mpz_t(), b.get_mpz_t());
        if (g <= 1) break;
        n /= g;
    }
}
static int cap_mpz(mpz_class n, int e, int cut) {
    unsigned long d = (e % 2 == 0) ? (unsigned long)e : 2UL * (unsigned long)e;
    unsigned long j0 = (unsigned long)(cut - 1) / d + 1;
    unsigned long p = 1UL + d * j0;
    int k = 0;
    while (n >= p) {
        n /= p;
        k++;
        p += d;
    }
    return k;
}

// Exact integer cap_phi_ap: max N s.t. K_d * prod_{i=0}^{N-1} (1 + s*(j0+i)) < 2^(phi(d)+2)
// Equivalent to log-free exact comparison using GMP mpz_class!
static int cap_phi_ap_exact_gmp(int d, int phi_d, const mpz_class& K_d, int cut,
                                unordered_map<int, int>& cache) {
    auto it = cache.find(d);
    if (it != cache.end()) return it->second;
    unsigned long s = (d % 2 == 0) ? (unsigned long)d : 2UL * (unsigned long)d;
    unsigned long j0 = (unsigned long)(cut - 1) / s + 1;
    unsigned long p = 1UL + s * j0;
    mpz_class rhs = 1;
    rhs <<= (phi_d + 2);
    mpz_class prod = K_d;
    int k = 0;
    while (prod * p < rhs) {
        prod *= p;
        k++;
        p += s;
    }
    cache[d] = k;
    return k;
}

static vector<int> get_divs(int n) {
    vector<int> ds;
    for (int i = 1; (long long)i * i <= n; ++i) {
        if (n % i == 0) {
            ds.push_back(i);
            if (i != n / i) ds.push_back(n / i);
        }
    }
    sort(ds.begin(), ds.end());
    return ds;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    vector<int> spf(PMAX + 1, 0);
    for (int i = 2; i <= PMAX; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= PMAX)
                for (int j = i * i; j <= PMAX; j += i) if (!spf[j]) spf[j] = i;
        }
    }
    vector<int> phi(LMAX + 1);
    iota(phi.begin(), phi.end(), 0);
    for (int i = 2; i <= LMAX; ++i)
        if (phi[i] == i)
            for (int j = i; j <= LMAX; j += i) phi[j] -= phi[j] / i;

    vector<int> cnt_e(LMAX + 1, 0);
    vector<vector<int>> primes_of_e(D_CUT + 1);
    unordered_map<int, mpz_class> K_by_d;
    for (int p = 3; p <= PMAX; ++p) {
        if (spf[p] != p) continue;
        int x = p - 1;
        vector<pair<uint64_t,int>> fac;
        while (x > 1) {
            int q = spf[x], c = 0;
            while (x % q == 0) { x /= q; ++c; }
            fac.push_back({(uint64_t)q, c});
        }
        uint64_t o2 = mult_order(2, p, fac);
        if (o2 <= LMAX) {
            auto it = K_by_d.find((int)o2);
            if (it == K_by_d.end()) K_by_d[(int)o2] = mpz_class(p);
            else it->second *= p;
        }
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) {
                cnt_e[e]++;
                if (e <= D_CUT) primes_of_e[e].push_back(p);
            }
        }
    }
    auto t1 = chrono::steady_clock::now();
    cout << "Prime table ready in " << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";

    unordered_map<int, int> cap_cache;
    mpz_class one_mpz(1);

    // 1. Verify ALL Stage-A borderline cases (>= 0.99) in exact mpq_class!
    ifstream fsa("w42_border_ap.txt");
    vector<int> sa_L;
    {
        string line;
        while (getline(fsa, line)) {
            if (line.empty()) continue;
            stringstream ss(line);
            int L; ss >> L;
            sa_L.push_back(L);
        }
    }
    int sa_ok = 0, sa_fail = 0;
    mpq_class sa_worst_up = 0, sa_worst_S = 0, sa_worst_R = 0;
    int sa_worst_L = 0;
    for (int L : sa_L) {
        mpq_class S = 0, R = 0;
        for (int d : get_divs(L)) {
            if (cnt_e[d]) S += mpq_class(cnt_e[d], d);
            auto it = K_by_d.find(d);
            int c = cap_phi_ap_exact_gmp(d, phi[d], (it == K_by_d.end() ? one_mpz : it->second), PMAX, cap_cache);
            if (c > 0) R += mpq_class(c, d);
        }
        mpq_class up = S + R;
        if (S < mpq_class(95, 100) && up < 1) {
            sa_ok++;
            if (up > sa_worst_up) { sa_worst_up = up; sa_worst_L = L; sa_worst_S = S; sa_worst_R = R; }
        } else {
            sa_fail++;
            cerr << "STAGE-A FAIL L=" << L << " up=" << up.get_str() << "\n";
        }
    }
    mpq_class sa_def = mpq_class(1) - sa_worst_up;
    cout << "STAGE-A BORDERLINES EXACT GMP: total=" << sa_L.size() << " ok=" << sa_ok << " failed=" << sa_fail << "\n";
    cout << "  Worst: L=" << sa_worst_L
         << " S=" << sa_worst_S.get_str() << " (" << fixed << setprecision(10) << sa_worst_S.get_d() << ")"
         << " R_ap=" << sa_worst_R.get_str() << " (" << sa_worst_R.get_d() << ")"
         << " upper=" << sa_worst_up.get_str() << " (" << sa_worst_up.get_d() << ")"
         << " deficit=" << sa_def.get_str() << " (" << sa_def.get_d() << ")\n";

    // 2. Verify all 19 nonzero cap_ff(e) for e <= D_CUT
    unordered_map<int, int> nz_caps;
    ifstream fnz("w42_nz_caps_40k.txt");
    int e_nz, c_nz;
    mpz_class a, b, G, pe, mp_p;
    while (fnz >> e_nz >> c_nz) {
        a = 1; a <<= e_nz; a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)e_nz); b -= 1;
        mpz_gcd(G.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
        pe = G;
        int y = e_nz;
        while (y > 1) {
            int q = spf[y], sub = e_nz / q;
            a = 1; a <<= sub; a -= 1;
            mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)sub); b -= 1;
            mpz_gcd(G.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
            strip_mpz(pe, G);
            while (y % q == 0) y /= q;
        }
        for (int p : primes_of_e[e_nz]) { mp_p = p; strip_mpz(pe, mp_p); }
        int c_ex = (pe > 1) ? cap_mpz(pe, e_nz, PMAX) : 0;
        if (c_ex != c_nz) { cerr << "CAP MISMATCH e=" << e_nz << "\n"; return 1; }
        if (c_ex > 0) nz_caps[e_nz] = c_ex;
    }
    cout << "Verified all " << nz_caps.size() << " nonzero cap_ff(e) for e <= " << D_CUT << " in exact GMP.\n";

    // 3. Verify ALL Stage-A2 Hybrid borderline cases (>= 0.99) in exact mpq_class!
    ifstream fsa2("w42_border_a2.txt");
    vector<int> sa2_L;
    {
        string line;
        while (getline(fsa2, line)) {
            if (line.empty()) continue;
            stringstream ss(line);
            int L; ss >> L;
            sa2_L.push_back(L);
        }
    }
    int sa2_ok = 0, sa2_fail = 0;
    mpq_class sa2_worst_up = 0, sa2_worst_S = 0, sa2_worst_Rsm = 0, sa2_worst_Rtl = 0;
    int sa2_worst_L = 0;
    for (int L : sa2_L) {
        mpq_class S = 0, Rsm = 0, Rtl = 0;
        for (int d : get_divs(L)) {
            if (cnt_e[d]) S += mpq_class(cnt_e[d], d);
            auto itn = nz_caps.find(d);
            if (itn != nz_caps.end()) Rsm += mpq_class(itn->second, d);
            auto it = K_by_d.find(d);
            int c = cap_phi_ap_exact_gmp(d, phi[d], (it == K_by_d.end() ? one_mpz : it->second), PMAX, cap_cache);
            if (c > 0) Rtl += mpq_class(c, max(d, D_CUT));
        }
        mpq_class up = S + Rsm + Rtl;
        if (S < mpq_class(95, 100) && up < 1) {
            sa2_ok++;
            if (up > sa2_worst_up) {
                sa2_worst_up = up; sa2_worst_L = L;
                sa2_worst_S = S; sa2_worst_Rsm = Rsm; sa2_worst_Rtl = Rtl;
            }
        } else {
            sa2_fail++;
            cerr << "STAGE-A2 FAIL L=" << L << " up=" << up.get_str() << "\n";
        }
    }
    mpq_class sa2_def = mpq_class(1) - sa2_worst_up;
    cout << "STAGE-A2 BORDERLINES EXACT GMP: total=" << sa2_L.size() << " ok=" << sa2_ok << " failed=" << sa2_fail << "\n";
    cout << "  Worst: L=" << sa2_worst_L
         << " S=" << sa2_worst_S.get_str() << " (" << fixed << setprecision(10) << sa2_worst_S.get_d() << ")"
         << " R_sm=" << sa2_worst_Rsm.get_str()
         << " R_tl=" << sa2_worst_Rtl.get_str() << " (" << sa2_worst_Rtl.get_d() << ")"
         << " upper=" << sa2_worst_up.get_str() << " (" << sa2_worst_up.get_d() << ")"
         << " deficit=" << sa2_def.get_str() << " (" << sa2_def.get_d() << ")\n";

    // 4. Exact S_known for max_S_lt95 and max_S_overall
    for (int L : {1454640, 1441440}) {
        mpq_class S = 0;
        for (int d : get_divs(L)) if (cnt_e[d]) S += mpq_class(cnt_e[d], d);
        cout << "EXACT S_known L=" << L << ": " << S.get_str() << " (" << fixed << setprecision(12) << S.get_d() << ")\n";
    }
    auto t2 = chrono::steady_clock::now();
    cout << "DONE in " << fixed << setprecision(1) << chrono::duration<double>(t2 - t0).count() << "s\n";
    return (sa_fail == 0 && sa2_fail == 0) ? 0 : 1;
}
