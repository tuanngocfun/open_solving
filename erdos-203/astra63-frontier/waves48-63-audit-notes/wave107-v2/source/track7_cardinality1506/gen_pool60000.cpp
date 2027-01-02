#include <gmp.h>
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <chrono>

static inline mpz_class mulmod(const mpz_class& a, const mpz_class& b, const mpz_class& m) {
    return (a * b) % m;
}

static mpz_class pollard_rho(const mpz_class& n, uint64_t seed) {
    if ((n & 1) == 0) return 2;
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(seed);
    while (true) {
        mpz_class c = rng.get_z_range(n - 1) + 1;
        mpz_class x = rng.get_z_range(n);
        mpz_class y = x;
        mpz_class d = 1;
        mpz_class q = 1;
        mpz_class ys = x;
        const int m = 128;
        int r = 1;
        while (d == 1) {
            x = y;
            for (int i = 0; i < r; i++) {
                y = (y * y + c) % n;
            }
            int k = 0;
            while (k < r && d == 1) {
                ys = y;
                int lim = std::min(m, r - k);
                for (int i = 0; i < lim; i++) {
                    y = (y * y + c) % n;
                    mpz_class diff = x - y;
                    if (diff < 0) diff = -diff;
                    q = (q * diff) % n;
                }
                mpz_gcd(d.get_mpz_t(), q.get_mpz_t(), n.get_mpz_t());
                k += lim;
            }
            r <<= 1;
        }
        if (d == n) {
            do {
                ys = (ys * ys + c) % n;
                mpz_class diff = x - ys;
                if (diff < 0) diff = -diff;
                mpz_gcd(d.get_mpz_t(), diff.get_mpz_t(), n.get_mpz_t());
            } while (d == 1);
        }
        if (d < n) return d;
    }
}

static void factor_rec(const mpz_class& n, std::vector<mpz_class>& out, uint64_t& seed) {
    if (n <= 1) return;
    if (mpz_probab_prime_p(n.get_mpz_t(), 40) > 0) {
        out.push_back(n);
        return;
    }
    mpz_class d = pollard_rho(n, ++seed);
    factor_rec(d, out, seed);
    factor_rec(n / d, out, seed);
}

static void factor_full(mpz_class n, std::vector<mpz_class>& out, uint64_t& seed) {
    // Small trial division first
    static const unsigned small_p[] = {
        2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
        101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199
    };
    for (unsigned p : small_p) {
        while (mpz_divisible_ui_p(n.get_mpz_t(), p)) {
            out.push_back(p);
            mpz_divexact_ui(n.get_mpz_t(), n.get_mpz_t(), p);
        }
    }
    factor_rec(n, out, seed);
}

int main(int argc, char** argv) {
    int M = 60000;
    if (argc >= 2) M = std::stoi(argv[1]);
    std::string outpath = (argc >= 3) ? argv[2] : "/tmp/track7/data/order60000_pool.txt";

    auto t0 = std::chrono::steady_clock::now();

    std::vector<mpz_class> order_prod(M + 1, 1);
    std::vector<std::pair<mpz_class, int>> pairs;
    std::vector<int> nonunit_d;
    uint64_t seed = 123456789ULL;

    mpz_class a, b, g, tmp;
    for (int e = 1; e <= M; ++e) {
        mpz_ui_pow_ui(a.get_mpz_t(), 2, e);
        a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, e);
        b -= 1;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());

        // Remove primes from all proper divisors d | e using already-found order_prod[d]
        for (int d : nonunit_d) {
            if (e % d == 0) {
                while (true) {
                    mpz_gcd(tmp.get_mpz_t(), g.get_mpz_t(), order_prod[d].get_mpz_t());
                    if (tmp == 1) break;
                    mpz_divexact(g.get_mpz_t(), g.get_mpz_t(), tmp.get_mpz_t());
                }
            }
        }
        if (g > 1) {
            std::vector<mpz_class> facs;
            factor_full(g, facs, seed);
            std::sort(facs.begin(), facs.end());
            facs.erase(std::unique(facs.begin(), facs.end()), facs.end());
            mpz_class prod = 1;
            for (const auto& p : facs) {
                if (p > 3) {
                    prod *= p;
                    pairs.emplace_back(p, e);
                }
            }
            if (prod > 1) {
                order_prod[e] = prod;
                nonunit_d.push_back(e);
            }
        }
        if (e % 10000 == 0) {
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            std::cerr << "e=" << e << " primes=" << pairs.size()
                      << " elapsed=" << sec << "s\n";
        }
    }

    // Sort by (e, p) or p
    std::sort(pairs.begin(), pairs.end(), [](const auto& x, const auto& y) {
        if (x.first != y.first) return x.first < y.first;
        return x.second < y.second;
    });

    std::ofstream ofs(outpath);
    for (const auto& kv : pairs) {
        ofs << kv.first.get_str() << " " << kv.second << "\n";
    }
    ofs.close();

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::cerr << "DONE M=" << M << " primes=" << pairs.size()
              << " total_elapsed=" << sec << "s\n";
    return 0;
}
