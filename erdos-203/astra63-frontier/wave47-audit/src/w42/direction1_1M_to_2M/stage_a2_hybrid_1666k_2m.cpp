#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 2000000;
static constexpr int PMAX = 4000000;
static constexpr int D_CUT = 30000;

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

    vector<int> cnt_e(LMAX + 1, 0);
    vector<vector<int>> primes_of_e(D_CUT + 1);
    for (int p = 5; p <= PMAX; ++p) {
        if (spf[p] != p) continue;
        int x = p - 1;
        vector<pair<uint64_t,int>> fac;
        while (x > 1) {
            int q = spf[x], c = 0;
            while (x % q == 0) { x /= q; ++c; }
            fac.push_back({(uint64_t)q, c});
        }
        uint64_t o2 = mult_order(2, p, fac);
        uint64_t o3 = mult_order(3, p, fac);
        uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
        if (e <= LMAX) {
            cnt_e[e]++;
            if (e <= D_CUT) primes_of_e[e].push_back(p);
        }
    }

    vector<int> cap_ap(LMAX + 1, 0);
    {
        ifstream fca("cap_ap_4m.txt");
        int d, c;
        while (fca >> d >> c) cap_ap[d] = c;
    }

    ifstream fin("rem_ap_1666k_2m.txt");
    vector<int> rem;
    int x;
    while (fin >> x) rem.push_back(x);
    fin.close();

    vector<uint8_t> need_e(D_CUT + 1, 0);
    for (int L : rem) {
        for (int d = 1; d * d <= L; ++d) {
            if (L % d == 0) {
                if (d <= D_CUT) need_e[d] = 1;
                if (L / d <= D_CUT) need_e[L / d] = 1;
            }
        }
    }
    int n_need = 0;
    for (int e = 1; e <= D_CUT; ++e) if (need_e[e]) n_need++;
    cerr << "Unique divisors e <= " << D_CUT << " in rem_ap: " << n_need << "\n";

    vector<int> cap_ff_e(D_CUT + 1, 0);
    vector<mpz_class> G_tab(D_CUT + 1, 0);
    mpz_class a, b, pe, mp_p;
    int nz_e = 0;
    auto t_ge0 = chrono::steady_clock::now();
    for (int e = 1; e <= D_CUT; ++e) {
        if (!need_e[e]) continue;
        a = 1; a <<= e; a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)e); b -= 1;
        mpz_gcd(G_tab[e].get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    }
    for (int e = 1; e <= D_CUT; ++e) {
        if (!need_e[e]) continue;
        pe = G_tab[e];
        if (pe <= 1) continue;
        int y = e;
        while (y > 1) {
            int q = spf[y];
            int sub = e / q;
            if (G_tab[sub] == 0) {
                a = 1; a <<= sub; a -= 1;
                mpz_ui_pow_ui(b.get_mpz_t(), 3, (unsigned long)sub); b -= 1;
                mpz_gcd(G_tab[sub].get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
            }
            strip_mpz(pe, G_tab[sub]);
            while (y % q == 0) y /= q;
        }
        for (int p : primes_of_e[e]) {
            mp_p = p;
            strip_mpz(pe, mp_p);
        }
        if (pe > 1) {
            int c = cap_mpz(pe, e, PMAX);
            cap_ff_e[e] = c;
            if (c > 0) nz_e++;
        }
    }
    ofstream fcf("cap_ff_30k_4m.txt");
    for (int e = 1; e <= D_CUT; ++e) if (cap_ff_e[e]) fcf << e << " " << cap_ff_e[e] << "\n";
    fcf.close();
    auto t_ge1 = chrono::steady_clock::now();
    cerr << "Computed exact cap_ff(e) for " << n_need << " e <= " << D_CUT
         << " in " << fixed << setprecision(2) << chrono::duration<double>(t_ge1 - t_ge0).count()
         << "s (nonzero caps: " << nz_e << ")\n";

    int closed_hyb = 0, still_rem = 0;
    double best_closed = 0.0; int best_closed_L = 0;
    vector<tuple<double, int, double, double, double>> rem2_info, border2_info;

    for (int L : rem) {
        double s = 0.0, r_small = 0.0, r_tail = 0.0;
        for (int d = 1; d * d <= L; ++d) {
            if (L % d != 0) continue;
            auto proc = [&](int e) {
                if (cnt_e[e]) s += (double)cnt_e[e] / (double)e;
                if (e <= D_CUT && cap_ff_e[e]) r_small += (double)cap_ff_e[e] / (double)e;
                if (cap_ap[e]) r_tail += (double)cap_ap[e] / (double)max(e, D_CUT);
            };
            proc(d);
            if (d != L / d) proc(L / d);
        }
        double tot = s + r_small + r_tail;
        if (tot < 1.0 - 1e-9) {
            closed_hyb++;
            if (tot > best_closed) { best_closed = tot; best_closed_L = L; }
            if (tot >= 0.99) border2_info.push_back({tot, L, s, r_small, r_tail});
        } else {
            still_rem++;
            rem2_info.push_back({tot, L, s, r_small, r_tail});
        }
    }
    auto t1 = chrono::steady_clock::now();
    cout << "Stage-A2 Hybrid (D_CUT=" << D_CUT << ") on " << rem.size() << " items in "
         << fixed << setprecision(2) << chrono::duration<double>(t1 - t0).count() << "s:\n";
    cout << "  Closed by Hybrid bound (<1-1e-9): " << closed_hyb << "\n";
    cout << "    of which borderline (>=0.99):   " << border2_info.size() << "\n";
    cout << "  Still remaining for exact G_L:    " << still_rem << "\n";
    cout << "  Worst closed by Hybrid: L=" << best_closed_L << " tot=" << fixed << setprecision(8) << best_closed << "\n";

    sort(rem2_info.rbegin(), rem2_info.rend());
    ofstream fout("rem_ap2_1666k_2m.txt");
    for (auto [tot, L, s, rs, rt] : rem2_info) fout << L << "\n";
    fout.close();

    sort(border2_info.rbegin(), border2_info.rend());
    ofstream fb2("border_ap2_1666k_2m.txt");
    for (auto [tot, L, s, rs, rt] : border2_info)
        fb2 << L << " " << setprecision(15) << s << " " << rs << " " << rt << " " << tot << "\n";
    fb2.close();
    return 0;
}
