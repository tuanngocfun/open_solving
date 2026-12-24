#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 4333333;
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

int main(int argc, char** argv) {
    string infile = (argc > 1) ? argv[1] : "rem_ap_4m_4333k.txt";
    int D_CUT = (argc > 2) ? atoi(argv[2]) : 25000;
    string outfile = (argc > 3) ? argv[3] : "rem_hyb_4m_4333k.txt";
    string borderfile = (argc > 4) ? argv[4] : "border_hyb_4m_4333k.txt";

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
            for (int j = i; j <= LMAX; j += i) { phi[j] -= phi[j] / i; mu[j] = -mu[j]; }
            if ((long long)i * i <= LMAX)
                for (int j = i * i; j <= LMAX; j += i * i) mu[j] = 0;
        }
    }

    vector<int> cnt_e(LMAX + 1, 0);
    vector<double> ln_o2_d(LMAX + 1, 0.0);
    vector<vector<int>> o2_primes(D_CUT + 1);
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
            if ((int)o2 <= D_CUT) o2_primes[o2].push_back(p);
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

    ifstream fin(infile);
    vector<int> rem_L;
    int x;
    while (fin >> x) rem_L.push_back(x);
    int N = (int)rem_L.size();

    auto compute_Md = [&](int d) -> mpz_class {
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
        return M;
    };

    unordered_map<int, mpz_class> M_cache;
    unordered_set<int> needed_small;
    for (int L : rem_L) {
        for (int i = 1; i * i <= L; ++i) {
            if (L % i != 0) continue;
            if (i <= 10000 && cap_d[i] > 0) needed_small.insert(i);
            int d2 = L / i;
            if (d2 <= 10000 && cap_d[d2] > 0) needed_small.insert(d2);
        }
    }
    for (int d : needed_small) M_cache[d] = compute_Md(d);
    auto t1 = chrono::steady_clock::now();
    cout << "Setup + cached " << M_cache.size() << " M_d (d<=10k) in "
         << fixed << setprecision(1) << chrono::duration<double>(t1 - t0).count() << "s\n";

    atomic<int> next_i(0), closed_hyb(0), rem_hyb(0);
    vector<char> is_closed(N, 0);
    vector<double> final_sum(N, 0.0);

    // Stop early at < 0.989 so we minimize borderlines >= 0.99!
    auto worker = [&]() {
        mpz_class three(3), r, g;
        while (true) {
            int i = next_i.fetch_add(1);
            if (i >= N) break;
            int L = rem_L[i];
            double S = 0.0, R = 0.0;
            vector<pair<double, int>> cands;
            for (int a = 1; a * a <= L; ++a) {
                if (L % a != 0) continue;
                for (int k = 0; k < 2; ++k) {
                    int d = (k == 0) ? a : (L / a);
                    if (k == 1 && d == a) continue;
                    if (cnt_e[d]) S += (double)cnt_e[d] / (double)d;
                    if (cap_d[d] > 0) {
                        double c = (double)cap_d[d] / (double)d;
                        R += c;
                        if (d <= D_CUT) cands.push_back({c, d});
                    }
                }
            }
            double upper = S + R;
            sort(cands.begin(), cands.end(), [](auto& A, auto& B){
                if ((A.second <= 3000) != (B.second <= 3000)) return A.second < B.second;
                return A.first > B.first;
            });
            for (auto [c_ub, d] : cands) {
                if (upper < 0.989) break;
                mpz_class M_local;
                const mpz_class* Mp = nullptr;
                auto it = M_cache.find(d);
                if (it != M_cache.end()) Mp = &it->second;
                else { M_local = compute_Md(d); Mp = &M_local; }
                const mpz_class& M = *Mp;
                double c_ex = 0.0;
                if (M > 1) {
                    mpz_powm_ui(r.get_mpz_t(), three.get_mpz_t(), (unsigned long)L, M.get_mpz_t());
                    r -= 1;
                    mpz_gcd(g.get_mpz_t(), M.get_mpz_t(), r.get_mpz_t());
                    if (g > 1) {
                        int c = cap_mpz(g, d, PMAX);
                        if (c > 0) c_ex = (double)c / (double)d;
                    }
                }
                upper -= (c_ub - c_ex);
            }
            final_sum[i] = upper;
            if (upper < 1.0 - 1e-10) {
                is_closed[i] = 1;
                closed_hyb.fetch_add(1);
            } else {
                rem_hyb.fetch_add(1);
            }
        }
    };

    thread th1(worker), th2(worker);
    th1.join(); th2.join();
    auto t2 = chrono::steady_clock::now();

    double max_cl = 0; int max_cl_L = 0;
    int border_cnt = 0;
    ofstream fo(outfile);
    ofstream fb(borderfile);
    for (int i = 0; i < N; ++i) {
        if (is_closed[i]) {
            if (final_sum[i] > max_cl) { max_cl = final_sum[i]; max_cl_L = rem_L[i]; }
            if (final_sum[i] >= 0.99) {
                fb << rem_L[i] << " " << setprecision(15) << final_sum[i] << "\n";
                border_cnt++;
            }
        } else {
            fo << rem_L[i] << "\n";
        }
    }
    fo.close();
    fb.close();

    cout << "Hybrid Stage-A2 (D_CUT=" << D_CUT << ", stop<0.989, 2 threads) done in "
         << fixed << setprecision(1) << chrono::duration<double>(t2 - t1).count() << "s\n";
    cout << "  Closed: " << closed_hyb.load() << " / " << N << "\n";
    cout << "  Borderline (>=0.99, saved to " << borderfile << "): " << border_cnt << "\n";
    cout << "  Still remaining: " << rem_hyb.load() << "\n";
    cout << "  Worst closed L=" << max_cl_L << " sum=" << fixed << setprecision(10) << max_cl << "\n";
    return 0;
}
