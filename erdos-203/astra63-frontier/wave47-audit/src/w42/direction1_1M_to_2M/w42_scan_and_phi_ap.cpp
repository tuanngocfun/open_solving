#include <bits/stdc++.h>
using namespace std;

static constexpr int L_LO = 1333334;
static constexpr int L_HI = 1666666;
static constexpr int LMAX = 2000000;
static constexpr int PMAX = 4000000;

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

// Rigorous upper bound on max N s.t. sum_{i=0}^{N-1} ln(p0 + i*s) <= rhs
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
    vector<double> ln_o2_d(LMAX + 1, 0.0);

    long long n_primes_5 = 0, n_used = 0;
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
            n_primes_5++;
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) {
                cnt_e[e]++;
                n_used++;
            }
        }
    }
    cerr << "Primes 5..4M: " << n_primes_5 << ", with e_p <= 2M: " << n_used << "\n";

    const double LN2 = log(2.0);
    vector<double> S(LMAX + 1, 0.0);
    vector<double> R_ap(LMAX + 1, 0.0);

    for (int d = 1; d <= LMAX; ++d) {
        if (cnt_e[d]) {
            double v = (double)cnt_e[d] / (double)d;
            for (int L = d; L <= LMAX; L += d) S[L] += v;
        }
        double rhs = ((double)phi[d] + 2.0) * LN2 - ln_o2_d[d];
        int c = cap_ap_ub(d, rhs);
        if (c > 0) {
            double v = (double)c / (double)d;
            for (int L = d; L <= LMAX; L += d) R_ap[L] += v;
        }
    }

    int ge_100 = 0, in_95_100 = 0, in_98_100 = 0, lt_95 = 0;
    int closed_ap = 0, rem_ap = 0;
    double max_S = 0.0; int max_S_L = 0;
    double max_S_lt95 = 0.0; int max_S_lt95_L = 0;
    double best_closed_sum = 0.0; int best_closed_L = 0;
    vector<tuple<double, int, double, double>> rem;
    vector<tuple<double, int, double, double>> border;
    vector<pair<double, int>> ge95_list;
    vector<pair<double, int>> bnd_list;

    for (int L = L_LO; L <= L_HI; ++L) {
        double s = S[L];
        if (fabs(s - 0.95) < 1e-5 || fabs(s - 1.0) < 1e-5) {
            bnd_list.push_back({s, L});
        }
        if (s > max_S) { max_S = s; max_S_L = L; }
        if (s >= 1.0) { ge_100++; ge95_list.push_back({s, L}); continue; }
        if (s >= 0.95) {
            in_95_100++;
            if (s >= 0.98) in_98_100++;
            ge95_list.push_back({s, L});
            continue;
        }
        lt_95++;
        if (s > max_S_lt95) { max_S_lt95 = s; max_S_lt95_L = L; }
        double tot = s + R_ap[L];
        if (tot < 1.0 - 1e-10) {
            closed_ap++;
            if (tot > best_closed_sum) { best_closed_sum = tot; best_closed_L = L; }
            if (tot >= 0.99) border.push_back({tot, L, s, R_ap[L]});
        } else {
            rem_ap++;
            rem.push_back({tot, L, s, R_ap[L]});
        }
    }

    auto t1 = chrono::steady_clock::now();
    cout << "Interval [" << L_LO << ", " << L_HI << "] total=" << (L_HI - L_LO + 1)
         << " time=" << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";
    cout << "  Primes 5..4M:         " << n_primes_5 << " (with e_p <= 2M: " << n_used << ")\n";
    cout << "  S_known >= 1.00:      " << ge_100 << "\n";
    cout << "  S_known in [0.95,1):  " << in_95_100 << " (of which >=0.98: " << in_98_100 << ")\n";
    cout << "  S_known < 0.95:       " << lt_95 << "\n";
    cout << "  Check sum:            " << (ge_100 + in_95_100 + lt_95) << "\n";
    cout << "  Boundary |S-0.95|<1e-5 or |S-1|<1e-5: " << bnd_list.size() << "\n";
    cout << "  Stage-A closed (R_phi_AP < 1-1e-10): " << closed_ap
         << " (" << fixed << setprecision(2) << (100.0 * closed_ap / lt_95) << "%)\n";
    cout << "    of which borderline (>=0.99):      " << border.size() << "\n";
    cout << "  Stage-B remaining:                   " << rem_ap << "\n";
    cout << "  Max S_known overall:  L=" << max_S_L << " S=" << fixed << setprecision(10) << max_S << "\n";
    cout << "  Max S_known < 0.95:   L=" << max_S_lt95_L << " S=" << fixed << setprecision(10) << max_S_lt95 << "\n";
    cout << "  Worst Stage-A closed: L=" << best_closed_L << " S=" << fixed << setprecision(8) << S[best_closed_L]
         << " R_ap=" << R_ap[best_closed_L] << " sum=" << best_closed_sum << "\n";

    ofstream f_rem("/working_dir/c_327eaea11dfe0efd/w42_rem_ap.txt");
    sort(rem.rbegin(), rem.rend());
    for (auto [tot, L, s, r] : rem) f_rem << L << "\n";
    f_rem.close();

    ofstream f_bor("/working_dir/c_327eaea11dfe0efd/w42_border_ap.txt");
    sort(border.rbegin(), border.rend());
    for (auto [tot, L, s, r] : border) f_bor << L << " " << setprecision(12) << s << " " << r << " " << tot << "\n";
    f_bor.close();

    ofstream f_bnd("/working_dir/c_327eaea11dfe0efd/w42_boundary_S.txt");
    for (auto [s, L] : bnd_list) f_bnd << L << " " << setprecision(15) << s << "\n";
    f_bnd.close();

    ofstream f_ge("/working_dir/c_327eaea11dfe0efd/w42_ge95.txt");
    sort(ge95_list.rbegin(), ge95_list.rend());
    for (auto [s, L] : ge95_list) f_ge << L << " " << setprecision(15) << s << "\n";
    f_ge.close();

    return 0;
}
