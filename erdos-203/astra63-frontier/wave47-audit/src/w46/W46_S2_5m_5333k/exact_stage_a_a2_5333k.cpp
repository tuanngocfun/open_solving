#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;

static constexpr int LMAX = 5333333;
static constexpr int PMAX = 12000000;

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
    while (n >= p) { n /= p; k++; p += d; }
    return k;
}

static int cap_phi_ap_exact_gmp(int d, int phi_d, const mpz_class& K_d, int cut) {
    unsigned long s = (d % 2 == 0) ? (unsigned long)d : 2UL * (unsigned long)d;
    unsigned long j0 = (unsigned long)(cut - 1) / s + 1;
    unsigned long p = 1UL + s * j0;
    size_t kd_bits = (K_d <= 1) ? 1 : mpz_sizeinbase(K_d.get_mpz_t(), 2);
    size_t p_bits = 64 - __builtin_clzll(p);
    if ((long long)kd_bits + (long long)p_bits - 2 >= (long long)phi_d + 2) return 0;

    mpz_class rhs = 1;
    rhs <<= (phi_d + 2);
    mpz_class prod = K_d;
    int k = 0;
    while (true) {
        prod *= p;
        if (prod >= rhs) break;
        k++;
        p += s;
    }
    return k;
}

int main(int argc, char** argv) {
    string mode = (argc > 1) ? argv[1] : "stage_a";
    string infile = (argc > 2) ? argv[2] : "border_ap_5m_5333k.txt";
    int D_CUT = (argc > 3) ? atoi(argv[3]) : 60000;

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
        if (o2 <= LMAX) o2_primes[o2].push_back(p);
        if (p >= 5) {
            uint64_t o3 = mult_order(3, p, fac);
            uint64_t e = (o2 / std::gcd(o2, o3)) * o3;
            if (e <= LMAX) cnt_e[e]++;
        }
    }

    ifstream fin(infile);
    vector<int> Ls;
    string line;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        int L;
        if (iss >> L) Ls.push_back(L);
    }

    unordered_map<int, int> cap_cache;
    unordered_map<int, mpz_class> M_cache;
    mutex cache_mtx;

    auto get_cap = [&](int d) -> int {
        {
            lock_guard<mutex> lk(cache_mtx);
            auto it = cap_cache.find(d);
            if (it != cap_cache.end()) return it->second;
        }
        long long lb_bits = 0;
        for (int p : o2_primes[d]) lb_bits += (63 - __builtin_clzll((unsigned long long)p));
        unsigned long s = (d % 2 == 0) ? (unsigned long)d : 2UL * (unsigned long)d;
        unsigned long j0 = (unsigned long)(PMAX - 1) / s + 1;
        unsigned long p0 = 1UL + s * j0;
        long long p0_lb = 63 - __builtin_clzll(p0);
        int c = 0;
        if (lb_bits + p0_lb < (long long)phi[d] + 2) {
            const auto& ps = o2_primes[d];
            function<mpz_class(size_t, size_t)> prod_tree = [&](size_t l, size_t r) -> mpz_class {
                if (l == r) return mpz_class(1);
                if (r - l == 1) return mpz_class(ps[l]);
                size_t m = l + (r - l) / 2;
                return prod_tree(l, m) * prod_tree(m, r);
            };
            mpz_class K = prod_tree(0, ps.size());
            c = cap_phi_ap_exact_gmp(d, phi[d], K, PMAX);
        }
        lock_guard<mutex> lk(cache_mtx);
        cap_cache[d] = c;
        return c;
    };

    auto get_Md = [&](int d) -> mpz_class {
        {
            lock_guard<mutex> lk(cache_mtx);
            auto it = M_cache.find(d);
            if (it != M_cache.end()) return it->second;
        }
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
        if (d <= 15000) {
            lock_guard<mutex> lk(cache_mtx);
            M_cache.emplace(d, M);
        }
        return M;
    };

    int N = (int)Ls.size();
    atomic<int> next_i(0), breaches(0);
    mutex res_mtx;
    mpq_class one(1), worst_up(0), worst_S(0), worst_R(0);
    int worst_L = 0;
    vector<int> breach_L;

    auto worker = [&]() {
        mpz_class three(3), r, g;
        while (true) {
            int idx = next_i.fetch_add(1);
            if (idx >= N) break;
            int L = Ls[idx];
            mpq_class S_k(0), R_tot(0);
            vector<pair<int, int>> cands;
            for (int a = 1; a * a <= L; ++a) {
                if (L % a != 0) continue;
                for (int k = 0; k < 2; ++k) {
                    int d = (k == 0) ? a : (L / a);
                    if (k == 1 && d == a) continue;
                    if (cnt_e[d]) S_k += mpq_class(cnt_e[d], d);
                    int c = get_cap(d);
                    if (c > 0) {
                        R_tot += mpq_class(c, d);
                        if (mode == "stage_a2" && d <= D_CUT) cands.push_back({d, c});
                    }
                }
            }
            mpq_class up = S_k + R_tot;
            if (mode == "stage_a2") {
                sort(cands.begin(), cands.end());
                for (auto [d, c_ub] : cands) {
                    if (up < one) break;
                    mpz_class M = get_Md(d);
                    int c_ex = 0;
                    if (M > 1) {
                        mpz_powm_ui(r.get_mpz_t(), three.get_mpz_t(), (unsigned long)L, M.get_mpz_t());
                        r -= 1;
                        mpz_gcd(g.get_mpz_t(), M.get_mpz_t(), r.get_mpz_t());
                        if (g > 1) c_ex = cap_mpz(g, d, PMAX);
                    }
                    up -= mpq_class(c_ub - c_ex, d);
                }
            }
            up.canonicalize();
            if (up >= one) {
                breaches.fetch_add(1);
                lock_guard<mutex> lk(res_mtx);
                breach_L.push_back(L);
            } else {
                lock_guard<mutex> lk(res_mtx);
                if (up > worst_up) {
                    worst_up = up; worst_L = L; worst_S = S_k; worst_R = up - S_k;
                }
            }
        }
    };

    thread th1(worker), th2(worker);
    th1.join(); th2.join();
    auto t1 = chrono::steady_clock::now();

    worst_S.canonicalize();
    worst_R.canonicalize();
    worst_up.canonicalize();
    mpq_class defc = one - worst_up;
    defc.canonicalize();

    cout << "EXACT GMP mpq_class check [" << mode << ", D_CUT=" << D_CUT << "] on " << infile << ":\n";
    cout << "  Total checked: " << N << " (time=" << fixed << setprecision(1)
         << chrono::duration<double>(t1 - t0).count() << "s)\n";
    cout << "  Breaches (exact upper >= 1): " << breaches.load() << "\n";
    if (!breach_L.empty()) {
        cout << "  First 10 breach L:";
        for (int i = 0; i < min(10, (int)breach_L.size()); ++i) cout << " " << breach_L[i];
        cout << "\n";
    }
    cout << "  Worst exact closed L=" << worst_L << "\n";
    cout << "    S_known = " << worst_S.get_str() << " (" << fixed << setprecision(12) << worst_S.get_d() << ")\n";
    cout << "    R       = " << worst_R.get_str() << " (" << fixed << setprecision(12) << worst_R.get_d() << ")\n";
    cout << "    upper   = " << worst_up.get_str() << " (" << fixed << setprecision(12) << worst_up.get_d() << ")\n";
    cout << "    deficit = " << defc.get_str() << " (" << fixed << setprecision(12) << defc.get_d() << ")\n";
    return 0;
}
