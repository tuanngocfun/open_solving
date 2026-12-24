#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int L_LO = 750001;
static constexpr int L_HI = 1000000;
static constexpr int LMAX = L_HI;
static constexpr int PMAX = 2000000;
static constexpr int D_CUT = 20000;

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
static int cap_ap_ub(int d, double rhs) {
    if (rhs <= 0) return 0;
    long long s = (d % 2 == 0) ? d : 2LL * d;
    long long j0 = (PMAX - 1) / s + 1;
    long long p0 = 1 + s * j0;
    if (log((double)p0) > rhs + 1e-7) return 0;
    double a = (double)p0 / (double)s;
    double lns = log((double)s);
    double lg_a = lgamma(a);
    double rhs_safe = rhs + 1e-7;
    int lo = 1, hi = (int)(rhs_safe / log((double)p0)) + 2;
    while (lo < hi) {
        int mid = lo + (hi - lo + 1) / 2;
        double lhs = mid * lns + lgamma(a + mid) - lg_a;
        if (lhs <= rhs_safe) lo = mid;
        else hi = mid - 1;
    }
    return lo;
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
    vector<double> ln_o2_d(LMAX + 1, 0.0);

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
        if (o2 <= LMAX) ln_o2_d[o2] += log((double)p);
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) {
                cnt_e[e]++;
                if (e <= D_CUT) primes_of_e[e].push_back(p);
            }
        }
    }

    const double LN2 = log(2.0);
    vector<int> cap_ap(LMAX + 1, 0);
    for (int d = 1; d <= LMAX; ++d) {
        double rhs = ((double)phi[d] + 2.0) * LN2 - ln_o2_d[d];
        cap_ap[d] = cap_ap_ub(d, rhs);
    }

    // Load rem_ap_750k_1m.txt
    ifstream fin("/working_dir/c_327eaea11dfe0efd/rem_ap_750k_1m.txt");
    vector<int> rem;
    int x;
    while (fin >> x) rem.push_back(x);
    fin.close();

    // Find all divisors e <= D_CUT of elements of rem that have cap_ap[e] > 0 (or actually any e <= D_CUT)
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

    // Compute exact G_e and cap_ff(e) for all e <= D_CUT with need_e[e] == 1
    // Note: for primitive part P_e, we just strip primes <= 2M from G_e! That is an even simpler valid upper bound
    // (or strip G_{e/q} too, even tighter!). Since stripping primes <= 2M from G_e leaves ALL primes > 2M with e_p = e
    // (and possibly some with e_p | e, which we can strip using G_{e/q}).
    vector<int> cap_ff_e(D_CUT + 1, 0);
    mpz_class a, b, G, pe, mp_p;
    int nz_e = 0;
    auto t_ge0 = chrono::steady_clock::now();
    // We can compute exact cap_ff_e by stripping ALL primes <= 2M in primes_of_e[e] after stripping G_{e/q}
    // Only need G_e for divisors of e too; just compute G_e for all e <= D_CUT with need_e[e].
    // Wait: computing G_e for e <= 20000 takes ~0.05ms each -> < 1s total!
    vector<mpz_class> G_tab(D_CUT + 1, 0);
    for (int e = 1; e <= D_CUT; ++e) {
        if (!need_e[e]) continue;
        // Compute G_e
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
    auto t_ge1 = chrono::steady_clock::now();
    cerr << "Computed exact cap_ff(e) for " << n_need << " e <= " << D_CUT
         << " in " << fixed << setprecision(2) << chrono::duration<double>(t_ge1 - t_ge0).count()
         << "s (nonzero caps: " << nz_e << ")\n";

    // Precompute S_known, R_ff_small, and R_ap_tail for all L <= LMAX
    // Using: sum_{p|G_L, p>2M} 1/e_p <= sum_{e|L, e<=D_CUT} cap_ff(e)/e + sum_{d|L} cap_ap(d)/max(d, D_CUT)
    // Wait: we only need to test L in rem!
    int closed_hyb = 0, still_rem = 0;
    double best_closed = 0.0; int best_closed_L = 0;
    vector<int> rem2;
    vector<tuple<double, int, double, double, double>> rem2_info;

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
        } else {
            still_rem++;
            rem2.push_back(L);
            rem2_info.push_back({tot, L, s, r_small, r_tail});
        }
    }
    auto t1 = chrono::steady_clock::now();
    cout << "Stage-A2 Hybrid (D_CUT=" << D_CUT << ") on " << rem.size() << " Stage-B items in "
         << fixed << setprecision(2) << chrono::duration<double>(t1 - t0).count() << "s:\n";
    cout << "  Closed by Hybrid bound (<1-1e-9): " << closed_hyb << "\n";
    cout << "  Still remaining for exact G_L:    " << still_rem << "\n";
    cout << "  Worst closed by Hybrid: L=" << best_closed_L << " tot=" << fixed << setprecision(8) << best_closed << "\n";

    sort(rem2_info.rbegin(), rem2_info.rend());
    cout << "\nTop 10 still remaining:\n";
    for (int i = 0; i < min(10, (int)rem2_info.size()); ++i) {
        auto [tot, L, s, rs, rt] = rem2_info[i];
        cout << "  L=" << L << " S=" << fixed << setprecision(6) << s
             << " r_small=" << rs << " r_tail=" << rt << " tot=" << tot << "\n";
    }

    ofstream fout("/working_dir/c_327eaea11dfe0efd/rem_ap2_750k_1m.txt");
    for (auto [tot, L, s, rs, rt] : rem2_info) fout << L << "\n";
    fout.close();
    return 0;
}
