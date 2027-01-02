#include <numeric>
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <chrono>

using namespace std;

// Deterministic Miller-Rabin for 64-bit integers using first 12 primes
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (unsigned __int128)a * b % m;
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
static bool is_prime_u64(uint64_t n) {
    if (n < 2) return false;
    static const uint64_t small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (uint64_t p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    uint64_t d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (uint64_t a : small) {
        uint64_t x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static uint64_t pollard_rho_u64(uint64_t n) {
    if (n % 2 == 0) return 2;
    for (uint64_t c = 1; ; c++) {
        uint64_t x = 2, y = 2, d = 1;
        auto f = [&](uint64_t v) { return (mulmod(v, v, n) + c) % n; };
        while (d == 1) {
            x = f(x);
            y = f(f(y));
            uint64_t diff = x > y ? x - y : y - x;
            d = std::gcd(diff, n);
        }
        if (d != n) return d;
    }
}

static void factor_mpz(mpz_class n, map<mpz_class, int>& out);

static void factor_u64(uint64_t n, map<mpz_class, int>& out) {
    if (n <= 1) return;
    if (is_prime_u64(n)) {
        out[mpz_class((unsigned long)n)]++;
        return;
    }
    uint64_t d = pollard_rho_u64(n);
    factor_u64(d, out);
    factor_u64(n / d, out);
}

static void factor_mpz(mpz_class n, map<mpz_class, int>& out) {
    if (n <= 1) return;
    if (n.fits_ulong_p()) {
        factor_u64(n.get_ui(), out);
        return;
    }
    if (mpz_probab_prime_p(n.get_mpz_t(), 25) > 0) {
        out[n]++;
        return;
    }
    // Pollard's rho with Brent for big n
    mpz_class c = 1;
    while (true) {
        mpz_class x = 2, y = 2, d = 1;
        while (d == 1) {
            x = (x * x + c) % n;
            y = (y * y + c) % n;
            y = (y * y + c) % n;
            mpz_class diff = x > y ? x - y : y - x;
            mpz_gcd(d.get_mpz_t(), diff.get_mpz_t(), n.get_mpz_t());
        }
        if (d != n) {
            factor_mpz(d, out);
            factor_mpz(n / d, out);
            return;
        }
        c += 1;
    }
}

int main() {
    const int M = 60000;
    auto t0 = chrono::steady_clock::now();

    // Sieve smallest prime factor up to M
    vector<int> spf(M + 1, 0);
    for (int i = 2; i <= M; i++) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= M)
                for (int j = i * i; j <= M; j += i)
                    if (!spf[j]) spf[j] = i;
        }
    }

    // Track known primes by order d
    vector<vector<mpz_class>> by_order(M + 1);
    map<mpz_class, int> pool;
    // Also track distinct primes dividing raw gcd for speed: divide out primes of proper divisors
    size_t max_raw_bits = 0;
    int max_raw_d = 0;
    size_t total_valuations = 0;

    // Precompute divisors helper
    auto get_divisors = [&](int d) {
        vector<int> divs = {1};
        int x = d;
        while (x > 1) {
            int p = spf[x], c = 0;
            while (x % p == 0) { x /= p; c++; }
            int sz = divs.size();
            int pe = 1;
            for (int i = 0; i < c; i++) {
                pe *= p;
                for (int j = 0; j < sz; j++) divs.push_back(divs[j] * pe);
            }
        }
        sort(divs.begin(), divs.end());
        return divs;
    };

    for (int d = 1; d <= M; d++) {
        mpz_class a, b, g;
        mpz_ui_pow_ui(a.get_mpz_t(), 2, d); a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, d); b -= 1;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
        size_t bits = mpz_sizeinbase(g.get_mpz_t(), 2);
        if (bits > max_raw_bits) { max_raw_bits = bits; max_raw_d = d; }

        if (g == 1) continue;
        // Divide out primes of proper divisors of d
        auto divs = get_divisors(d);
        for (int e : divs) {
            if (e == d) continue;
            for (const auto& p : by_order[e]) {
                while (mpz_divisible_p(g.get_mpz_t(), p.get_mpz_t())) {
                    mpz_divexact(g.get_mpz_t(), g.get_mpz_t(), p.get_mpz_t());
                    total_valuations++;
                }
            }
            if (g == 1) break;
        }
        if (g == 1) continue;

        // First try arithmetic progression p = 1 + k*lcm(d,2) if g is large or small
        // Actually fast trial up to min(sqrt(g), 10^6) on 1 + k*step finds almost everything instantly!
        mpz_class step = (d % 2 == 0) ? d : 2 * d;
        mpz_class g_rem = g;
        if (!g_rem.fits_ulong_p()) {
            // Try p = 1 + k*step for k = 1..200000 if needed, or Pollard rho
            // Pollard rho is actually faster for general large numbers, but trial on 1+k*step is blazingly fast for small primes
            for (uint64_t k = 1; k <= 50000; k++) {
                uint64_t p = 1 + k * step.get_ui();
                if (mpz_divisible_ui_p(g_rem.get_mpz_t(), p)) {
                    if (is_prime_u64(p)) {
                        mpz_class pm((unsigned long)p);
                        by_order[d].push_back(pm);
                        pool[pm] = d;
                        while (mpz_divisible_ui_p(g_rem.get_mpz_t(), p)) {
                            mpz_divexact_ui(g_rem.get_mpz_t(), g_rem.get_mpz_t(), p);
                            total_valuations++;
                        }
                        if (g_rem == 1) break;
                        if (mpz_probab_prime_p(g_rem.get_mpz_t(), 25) > 0) break;
                    }
                }
            }
        }
        if (g_rem > 1) {
            map<mpz_class, int> fac;
            factor_mpz(g_rem, fac);
            for (const auto& [p, cnt] : fac) {
                by_order[d].push_back(p);
                pool[p] = d;
                total_valuations += cnt;
            }
        }
        if (d % 5000 == 0) {
            auto t1 = chrono::steady_clock::now();
            double sec = chrono::duration<double>(t1 - t0).count();
            cerr << "d=" << d << " pool=" << pool.size() << " max_raw=" << max_raw_bits << "@" << max_raw_d << " t=" << sec << "s\n";
        }
    }

    auto t1 = chrono::steady_clock::now();
    double sec = chrono::duration<double>(t1 - t0).count();
    cerr << "DONE M=" << M << " pool=" << pool.size() << " vals=" << total_valuations
         << " max_raw=" << max_raw_bits << "@" << max_raw_d << " t=" << sec << "s\n";

    // Write sorted by (e, p) or p
    for (const auto& [p, e] : pool) {
        cout << p.get_str() << " " << e << "\n";
    }
    return 0;
}
