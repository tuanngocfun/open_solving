#include <gmpxx.h>
#include <iostream>

// Direct single GMP half-GCD: gcd(2^L - 1, 3^L - 1).
// ~1.9x faster than 4-way even split for L ~ 5-6M because GMP half-GCD is O(n log^2 n).
int main() {
    unsigned long L;
    while (std::cin >> L) {
        if (L == 0) return 1;
        mpz_class x, y, g;
        mpz_ui_pow_ui(x.get_mpz_t(), 2, L);
        mpz_ui_pow_ui(y.get_mpz_t(), 3, L);
        --x; --y;
        mpz_gcd(g.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
        // Verify gcd(g, 6) == 1 and 2^L ≡ 3^L ≡ 1 (mod g)
        if (mpz_even_p(g.get_mpz_t()) || mpz_fdiv_ui(g.get_mpz_t(), 3) == 0) {
            std::cerr << "FAIL gcd(G,6)!=1 for L=" << L << std::endl;
            return 2;
        }
        mpz_class r2, r3, two(2), three(3);
        mpz_powm_ui(r2.get_mpz_t(), two.get_mpz_t(), L, g.get_mpz_t());
        mpz_powm_ui(r3.get_mpz_t(), three.get_mpz_t(), L, g.get_mpz_t());
        if (r2 != 1 || r3 != 1) {
            std::cerr << "FAIL powm != 1 for L=" << L << std::endl;
            return 3;
        }
        std::cout << L << " " << g.get_str(16) << std::endl;
    }
    return 0;
}
