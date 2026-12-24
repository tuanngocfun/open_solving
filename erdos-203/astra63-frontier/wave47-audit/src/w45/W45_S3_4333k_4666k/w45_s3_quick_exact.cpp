#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 4666666;
static constexpr int PMAX = 10000000;
static constexpr int D_CUT = 60000;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (uint64_t)((__uint128_t)a * b % m); }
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
    while (n >= p) { n /= p; k++; p += d; }
    return k;
}
static vector<int> get_divs(int n) {
    vector<int> ds;
    for (int i = 1; (long long)i * i <= n; ++i)
        if (n % i == 0) { ds.push_back(i); if (i != n / i) ds.push_back(n / i); }
    sort(ds.begin(), ds.end()); return ds;
}

int main(int argc, char** argv) {
    auto t0 = chrono::steady_clock::now();
    vector<int> spf(PMAX + 1, 0);
    for (int i = 2; i <= PMAX; ++i)
        if (!spf[i]) { spf[i] = i; if ((long long)i * i <= PMAX) for (int j = i * i; j <= PMAX; j += i) if (!spf[j]) spf[j] = i; }
    vector<int> phi(LMAX + 1); iota(phi.begin(), phi.end(), 0);
    for (int i = 2; i <= LMAX; ++i) if (phi[i] == i) for (int j = i; j <= LMAX; j += i) phi[j] -= phi[j] / i;
    vector<int> cnt_e(LMAX + 1, 0);
    vector<vector<int>> primes_of_e(D_CUT + 1);
    unordered_map<int, vector<int>> o2p;
    for (int p = 3; p <= PMAX; ++p) {
        if (spf[p] != p) continue;
        int x = p - 1; vector<pair<uint64_t,int>> fac;
        while (x > 1) { int q = spf[x], c = 0; while (x % q == 0) { x /= q; ++c; } fac.push_back({(uint64_t)q, c}); }
        uint64_t o2 = mult_order(2, p, fac);
        if (o2 <= LMAX) o2p[(int)o2].push_back(p);
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) {
                cnt_e[e]++;
                if (e <= D_CUT) primes_of_e[e].push_back(p);
            }
        }
    }

    unordered_map<int, int> cap_cache;
    int gmp_fb = 0;
    auto cap_cert = [&](int d) -> int {
        auto cit = cap_cache.find(d);
        if (cit != cap_cache.end()) return cit->second;
        double target = (double)(phi[d] + 2);
        double log2K_lo = 0, log2K_hi = 0;
        auto it = o2p.find(d);
        if (it != o2p.end()) {
            for (int p : it->second) {
                double v = log2((double)p);
                log2K_lo += v * (1 - 1e-13) - 1e-13;
                log2K_hi += v * (1 + 1e-13) + 1e-13;
            }
        }
        unsigned long s = (d % 2 == 0) ? (unsigned long)d : 2UL * (unsigned long)d;
        unsigned long p0 = 1UL + s * ((unsigned long)(PMAX - 1) / s + 1);
        double acc_lo = log2K_lo;
        for (int k = 0; k < 1000000; ++k) {
            double lp = log2((double)(p0 + (unsigned long)k * s));
            double lp_lo = lp * (1 - 1e-13) - 1e-13;
            if (acc_lo + lp_lo > target + 1e-6) {
                return cap_cache[d] = k;
            }
            acc_lo += lp_lo;
        }
        gmp_fb++;
        mpz_class rhs = 1; rhs <<= (phi[d] + 2);
        mpz_class prod = 1;
        if (it != o2p.end()) for (int p : it->second) prod *= p;
        unsigned long p = p0; int k = 0;
        while (prod * p < rhs) { prod *= p; k++; p += s; }
        return cap_cache[d] = k;
    };

    // 1. Verify all nonzero cap_ff(e) for e <= D_CUT in exact GMP
    unordered_map<int, int> nz60;
    ifstream fnz("/working_dir/c_68bd52ea01ad6b71/w45_s3_nz_caps_60k.txt");
    int e0, c0;
    mpz_class a, b, G, pe, mp_p;
    while (fnz >> e0 >> c0) {
        a = 1; a <<= e0; a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)e0); b -= 1;
        mpz_gcd(G.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
        pe = G;
        int y = e0;
        while (y > 1) {
            int q = spf[y], sub = e0 / q;
            a = 1; a <<= sub; a -= 1;
            mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)sub); b -= 1;
            mpz_gcd(G.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
            strip_mpz(pe, G);
            while (y % q == 0) y /= q;
        }
        for (int p : primes_of_e[e0]) { mp_p = p; strip_mpz(pe, mp_p); }
        int c_ex = (pe > 1) ? cap_mpz(pe, e0, PMAX) : 0;
        if (c_ex != c0) { cerr << "CAP MISMATCH e=" << e0 << " got=" << c_ex << " exp=" << c0 << "\n"; return 1; }
        if (c_ex > 0) nz60[e0] = c_ex;
    }
    cout << "NZ_CAPS_60K VERIFIED EXACT GMP: " << nz60.size() << " / " << nz60.size() << " ok\n";

    // 2. Verify all Stage-A borderlines
    ifstream fsa("/working_dir/c_68bd52ea01ad6b71/w45_s3_border_ap.txt");
    int sa_tot = 0, sa_ok = 0, sa_fail = 0, sa_wL = 0; mpq_class sa_wS=0, sa_wR=0, sa_wU=0;
    { string ln; while (getline(fsa, ln)) { if (ln.empty()) continue; int L; stringstream(ln) >> L; sa_tot++;
        mpq_class S=0, R=0;
        for (int d : get_divs(L)) { if (cnt_e[d]) S += mpq_class(cnt_e[d], d); int c = cap_cert(d); if (c) R += mpq_class(c, d); }
        mpq_class U = S + R;
        if (S < mpq_class(95, 100) && U < 1) { sa_ok++; if (U > sa_wU) { sa_wU=U; sa_wL=L; sa_wS=S; sa_wR=R; } }
        else { sa_fail++; cerr << "SA FAIL L=" << L << "\n"; }
    } }
    mpq_class sa_def = mpq_class(1) - sa_wU;
    cout << "STAGE-A BORDERLINES (certified ub, mpq_class): total=" << sa_tot << " ok=" << sa_ok << " failed=" << sa_fail << " gmp_fb=" << gmp_fb << "\n";
    cout << "  Worst: L=" << sa_wL << " S=" << sa_wS.get_str() << " (" << fixed << setprecision(10) << sa_wS.get_d()
         << ") R_ap=" << sa_wR.get_str() << " (" << sa_wR.get_d() << ") upper=" << sa_wU.get_str() << " (" << sa_wU.get_d()
         << ") deficit=" << sa_def.get_str() << " (" << sa_def.get_d() << ")\n";

    // 3. Verify all Stage-A2 borderlines
    ifstream fsa2("/working_dir/c_68bd52ea01ad6b71/w45_s3_border_a2.txt");
    int sa2_tot = 0, sa2_ok = 0, sa2_fail = 0, sa2_wL = 0; mpq_class sa2_wS=0, sa2_wRs=0, sa2_wRt=0, sa2_wU=0;
    { string ln; while (getline(fsa2, ln)) { if (ln.empty()) continue; int L; stringstream(ln) >> L; sa2_tot++;
        mpq_class S=0, Rs=0, Rt=0;
        for (int d : get_divs(L)) {
            if (cnt_e[d]) S += mpq_class(cnt_e[d], d);
            auto it = nz60.find(d); if (it != nz60.end()) Rs += mpq_class(it->second, d);
            int c = cap_cert(d); if (c) Rt += mpq_class(c, max(d, D_CUT));
        }
        mpq_class U = S + Rs + Rt;
        if (S < mpq_class(95, 100) && U < 1) { sa2_ok++; if (U > sa2_wU) { sa2_wU=U; sa2_wL=L; sa2_wS=S; sa2_wRs=Rs; sa2_wRt=Rt; } }
        else { sa2_fail++; cerr << "SA2 FAIL L=" << L << "\n"; }
    } }
    mpq_class sa2_def = mpq_class(1) - sa2_wU;
    cout << "STAGE-A2 BORDERLINES (certified ub, mpq_class): total=" << sa2_tot << " ok=" << sa2_ok << " failed=" << sa2_fail << " gmp_fb_tot=" << gmp_fb << "\n";
    cout << "  Worst: L=" << sa2_wL << " S=" << sa2_wS.get_str() << " (" << fixed << setprecision(10) << sa2_wS.get_d()
         << ") R_sm=" << sa2_wRs.get_str() << " R_tl=" << sa2_wRt.get_str() << " (" << sa2_wRt.get_d()
         << ") upper=" << sa2_wU.get_str() << " (" << sa2_wU.get_d()
         << ") deficit=" << sa2_def.get_str() << " (" << sa2_def.get_d() << ")\n";

    // 4. Exact S_known for any L values passed as argv[1..]
    for (int i = 1; i < argc; ++i) {
        int L = atoi(argv[i]);
        mpq_class S = 0; for (int d : get_divs(L)) if (cnt_e[d]) S += mpq_class(cnt_e[d], d);
        cout << "EXACT S_known L=" << L << ": " << S.get_str() << " (" << fixed << setprecision(12) << S.get_d() << ")\n";
    }
    cout << "DONE in " << fixed << setprecision(1) << chrono::duration<double>(chrono::steady_clock::now()-t0).count() << "s\n";
    return (sa_fail == 0 && sa2_fail == 0) ? 0 : 1;
}
