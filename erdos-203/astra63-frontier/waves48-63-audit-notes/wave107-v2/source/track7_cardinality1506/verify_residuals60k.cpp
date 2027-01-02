#include <gmp.h>
#include <gmpxx.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <chrono>

int main() {
    auto t0 = std::chrono::steady_clock::now();
    const int CAP = 60000;
    std::vector<mpz_class> order_prod(CAP + 1, 1);
    std::vector<int> nonunit;
    int count = 0;

    std::ifstream ifs("/tmp/track7/data/order60000_pool.txt");
    std::string ps;
    int e;
    while (ifs >> ps >> e) {
        mpz_class p(ps);
        if (p <= 3 || e < 1 || e > CAP) {
            std::cerr << "BAD ENTRY " << ps << " " << e << "\n";
            return 1;
        }
        if (mpz_probab_prime_p(p.get_mpz_t(), 40) == 0) {
            std::cerr << "NOT PRIME " << ps << "\n";
            return 1;
        }
        if (order_prod[e] == 1) nonunit.push_back(e);
        order_prod[e] *= p;
        count++;
    }
    std::sort(nonunit.begin(), nonunit.end());

    mpz_class a, b, g, tmp;
    for (int d = 1; d <= CAP; ++d) {
        mpz_ui_pow_ui(a.get_mpz_t(), 2, d); a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, d); b -= 1;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
        for (int k : nonunit) {
            if (k > d) break;
            if (d % k == 0) {
                while (true) {
                    mpz_gcd(tmp.get_mpz_t(), g.get_mpz_t(), order_prod[k].get_mpz_t());
                    if (tmp == 1) break;
                    mpz_divexact(g.get_mpz_t(), g.get_mpz_t(), tmp.get_mpz_t());
                }
            }
        }
        if (g != 1) {
            std::cerr << "NONUNIT RESIDUAL AT d=" << d << ": " << g.get_str() << "\n";
            return 1;
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "PASS: " << count << " primes, all " << CAP << " unit gcd residuals verified in " << sec << "s\n";
    return 0;
}
