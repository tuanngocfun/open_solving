#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 1000000;
static constexpr int PMAX = 2000000;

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

    vector<int> phi(LMAX + 1), mu(LMAX + 1, 1);
    iota(phi.begin(), phi.end(), 0);
    for (int i = 2; i <= LMAX; ++i) {
        if (phi[i] == i) {
            for (int j = i; j <= LMAX; j += i) {
                phi[j] -= phi[j] / i;
                mu[j] = -mu[j];
            }
            if ((long long)i * i <= LMAX)
                for (int j = i * i; j <= LMAX; j += i * i) mu[j] = 0;
        }
    }

    vector<int> cnt_e(LMAX + 1, 0);
    vector<double> ln_o2_d(LMAX + 1, 0.0);
    vector<vector<int>> o2_primes(LMAX + 1);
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
            ln_o2_d[o2] += log((double)p);
            if (o2 <= 50000) o2_primes[o2].push_back(p);
        }
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) cnt_e[e]++;
        }
    }

    const double LN2 = log(2.0);
    vector<int> cap_d(LMAX + 1, 0);
    for (int d = 1; d <= LMAX; ++d) {
        double rhs = ((double)phi[d] + 2.0) * LN2 - ln_o2_d[d];
        cap_d[d] = cap_ap_ub(d, rhs);
    }

    // Load rem_ap_500k_750k.txt
    ifstream fin("rem_ap_500k_750k.txt");
    vector<int> rem_L;
    int x;
    while (fin >> x) rem_L.push_back(x);

    // Check which d | L with cap_d[d] > 0 occur most frequently and contribute the most
    map<int, int> d_freq;
    for (int L : rem_L) {
        for (int i = 1; i * i <= L; ++i) {
            if (L % i == 0) {
                if (cap_d[i] > 0) d_freq[i]++;
                if (i != L / i && cap_d[L / i] > 0) d_freq[L / i]++;
            }
        }
    }
    vector<tuple<double, int, int, int>> top_d;
    for (auto [d, f] : d_freq) {
        double contrib = (double)cap_d[d] / (double)d;
        if (d <= 20000) top_d.push_back({contrib * f, d, f, cap_d[d]});
    }
    sort(top_d.rbegin(), top_d.rend());
    cout << "Distinct d with cap_d[d] > 0 in rem_ap: " << d_freq.size() << "\n";
    cout << "Top 15 d (by freq * cap_d/d, d <= 20000):\n";
    for (int i = 0; i < min(15, (int)top_d.size()); ++i) {
        auto [sc, d, f, c] = top_d[i];
        cout << "  d=" << d << " phi(d)=" << phi[d] << " cap=" << c << " c/d=" << fixed << setprecision(6) << (double)c/d << " freq=" << f << " total=" << sc << "\n";
    }
    // Check if there are d > 20000 with big c/d
    int big_cnt = 0;
    for (auto [d, f] : d_freq) {
        if (d > 20000 && (double)cap_d[d] / d > 0.01) big_cnt++;
    }
    cout << "d > 20000 with cap_d/d > 0.01: " << big_cnt << "\n";
    // Print how many L are closed if we simply use EXACT M_d = strip(Phi_d(2), K_d) for d <= 5000
    // First compute M_d for d <= 5000 with cap_d[d] > 0 and d in d_freq
    auto t1 = chrono::steady_clock::now();
    cout << "Setup done in " << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";

    const int D_CUT = 3000;
    unordered_map<int, mpz_class> M_cache;
    for (auto [d, f] : d_freq) {
        if (d > D_CUT) continue;
        // Compute Phi_d(2) = prod_{k|d, mu[k]=1} (2^(d/k)-1) / prod_{k|d, mu[k]=-1} (2^(d/k)-1)
        mpz_class num(1), den(1), tmp;
        for (int k = 1; k * k <= d; ++k) {
            if (d % k == 0) {
                if (mu[k] == 1) { tmp = 1; tmp <<= (d / k); tmp -= 1; num *= tmp; }
                else if (mu[k] == -1) { tmp = 1; tmp <<= (d / k); tmp -= 1; den *= tmp; }
                int k2 = d / k;
                if (k2 != k) {
                    if (mu[k2] == 1) { tmp = 1; tmp <<= (d / k2); tmp -= 1; num *= tmp; }
                    else if (mu[k2] == -1) { tmp = 1; tmp <<= (d / k2); tmp -= 1; den *= tmp; }
                }
            }
        }
        mpz_class M = num / den;
        for (int p : o2_primes[d]) {
            mpz_class mp_p(p);
            strip_mpz(M, mp_p);
        }
        M_cache[d] = M;
    }
    auto t2 = chrono::steady_clock::now();
    cout << "Built M_cache for " << M_cache.size() << " divisors (d <= " << D_CUT << ") in "
         << fixed << setprecision(1) << chrono::duration<double>(t2 - t1).count() << "s\n";

    // Now test hybrid bound on all 17,997 rem_L
    int closed_hyb = 0, rem_hyb = 0;
    mpz_class three(3), r, g;
    vector<int> still_rem;
    double max_hyb_closed = 0; int max_hyb_L = 0;
    for (int L : rem_L) {
        double S = 0.0, R = 0.0;
        for (int i = 1; i * i <= L; ++i) {
            if (L % i != 0) continue;
            for (int k = 0; k < 2; ++k) {
                int d = (k == 0) ? i : (L / i);
                if (k == 1 && d == i) continue;
                if (cnt_e[d]) S += (double)cnt_e[d] / (double)d;
                if (cap_d[d] <= 0) continue;
                if (d <= D_CUT) {
                    const mpz_class& M = M_cache[d];
                    if (M > 1) {
                        mpz_powm_ui(r.get_mpz_t(), three.get_mpz_t(), (unsigned long)L, M.get_mpz_t());
                        r -= 1;
                        mpz_gcd(g.get_mpz_t(), M.get_mpz_t(), r.get_mpz_t());
                        if (g > 1) {
                            int c = cap_mpz(g, d, PMAX);
                            if (c > 0) R += (double)c / (double)d;
                        }
                    }
                } else {
                    R += (double)cap_d[d] / (double)d;
                }
            }
        }
        if (S + R < 1.0 - 1e-10) {
            closed_hyb++;
            if (S + R > max_hyb_closed) { max_hyb_closed = S + R; max_hyb_L = L; }
        } else {
            rem_hyb++;
            still_rem.push_back(L);
        }
    }
    auto t3 = chrono::steady_clock::now();
    cout << "Hybrid Stage-A2 (exact Phi_d(2)/K_d vs 3^L-1 for d<=" << D_CUT << ") done in "
         << fixed << setprecision(1) << chrono::duration<double>(t3 - t2).count() << "s\n";
    cout << "  Closed: " << closed_hyb << " / " << rem_L.size() << "\n";
    cout << "  Still remaining: " << rem_hyb << "\n";
    cout << "  Worst closed L=" << max_hyb_L << " sum=" << fixed << setprecision(10) << max_hyb_closed << "\n";

    ofstream fo("rem_hyb_500k_750k.txt");
    for (int L : still_rem) fo << L << "\n";
    fo.close();

    return 0;
}
