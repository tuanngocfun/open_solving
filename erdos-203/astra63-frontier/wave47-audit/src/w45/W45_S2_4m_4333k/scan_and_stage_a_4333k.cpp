#include <bits/stdc++.h>
using namespace std;

static constexpr int LMAX = 4333333;
static constexpr int LLO  = 4000001;
static constexpr int LHI  = 4333333;
static constexpr int PMAX = 10000000;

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

static int cap_ap_ub(int d, double rhs) {
    if (rhs <= 0) return 0;
    long long s = (d % 2 == 0) ? d : 2LL * d;
    long long j0 = (PMAX - 1) / s + 1;
    long long p0 = 1 + s * j0;
    if (log((double)p0) > rhs) return 0;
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
            ++n_primes_5;
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) { cnt_e[e]++; ++n_used; }
        }
    }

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

    int ge_100 = 0, in_95_100 = 0;
    int total_lt95 = 0, closed_ap = 0, rem_ap = 0, border_ap = 0;
    double best_S = 0; int best_S_L = 0;
    double best_cl = 0; int best_cl_L = 0;
    vector<tuple<double, int, double, double>> rem, border;
    vector<int> near_95_list, near_100_list;

    for (int L = LLO; L <= LHI; ++L) {
        double s = S[L];
        if (s > best_S) { best_S = s; best_S_L = L; }
        if (fabs(s - 0.95) <= 1e-5) near_95_list.push_back(L);
        if (fabs(s - 1.00) <= 1e-5) near_100_list.push_back(L);

        if (s >= 1.0) { ge_100++; continue; }
        if (s >= 0.95) { in_95_100++; continue; }
        total_lt95++;
        double tot = s + R_ap[L];
        if (tot < 1.0 - 1e-10) {
            closed_ap++;
            if (tot > best_cl) { best_cl = tot; best_cl_L = L; }
            if (tot >= 0.99) {
                border_ap++;
                border.push_back({tot, L, s, R_ap[L]});
            }
        } else {
            rem_ap++;
            rem.push_back({tot, L, s, R_ap[L]});
        }
    }

    auto t1 = chrono::steady_clock::now();
    cout << "Primes 5..10M: " << n_primes_5 << ", with e_p <= 4333333: " << n_used
         << " (time=" << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s)\n";
    cout << "Partition for L in (" << (LLO-1) << ", " << LHI << "] (P = 10,000,000, LMAX = 4,333,333):\n";
    cout << "  Total:             " << (LHI - LLO + 1) << "\n";
    cout << "  S_known >= 1.0:    " << ge_100 << "\n";
    cout << "  [0.95, 1.0):       " << in_95_100 << "\n";
    cout << "  S_known < 0.95:    " << total_lt95 << "\n";
    cout << "    Stage-A closed:  " << closed_ap << " (" << fixed << setprecision(2) << 100.0 * closed_ap / total_lt95 << "%)\n";
    cout << "    Stage-A border (>=0.99, <1): " << border_ap << "\n";
    cout << "    Stage-B rem:     " << rem_ap << "\n";
    cout << "  Check sum == " << (ge_100 + in_95_100 + total_lt95) << "\n";
    cout << "  Max S_known overall: L=" << best_S_L << " S=" << fixed << setprecision(10) << best_S << "\n";
    cout << "  Near 0.95 (|S-0.95|<=1e-5): " << near_95_list.size() << "\n";
    cout << "  Near 1.00 (|S-1.00|<=1e-5): " << near_100_list.size() << "\n";
    cout << "  Worst Stage-A closed L=" << best_cl_L << " S=" << fixed << setprecision(10) << S[best_cl_L]
         << " R_ap=" << R_ap[best_cl_L] << " sum=" << best_cl << "\n";

    sort(rem.rbegin(), rem.rend());
    ofstream fout("rem_ap_4m_4333k.txt");
    for (auto [tot, L, s, r] : rem) fout << L << "\n";
    fout.close();

    sort(border.rbegin(), border.rend());
    ofstream fb("border_ap_4m_4333k.txt");
    for (auto [tot, L, s, r] : border) fb << L << " " << setprecision(15) << s << " " << r << "\n";
    fb.close();

    ofstream fn95("near_95_4m_4333k.txt");
    for (int L : near_95_list) fn95 << L << "\n";
    fn95.close();

    ofstream fn100("near_100_4m_4333k.txt");
    for (int L : near_100_list) fn100 << L << "\n";
    fn100.close();

    ofstream fs945("S_ge_0945_4m_4333k.txt");
    int cnt_945 = 0;
    for (int L = LLO; L <= LHI; ++L) {
        if (S[L] >= 0.945 && S[L] < 0.95) { fs945 << L << "\n"; cnt_945++; }
    }
    fs945.close();
    cout << "  Saved S in [0.945, 0.95): " << cnt_945 << " cases\n";

    return 0;
}
