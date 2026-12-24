#include <gmpxx.h>
#include <iostream>

// Exact odd gcd(2^L - 1, 3^L - 1) using exact coprime split for even L = 2*k:
// 2^(2k)-1 = (2^k-1)(2^k+1) coprime; 3^(2k)-1 = (3^k-1)(3^k+1) with gcd=2.
// Since gcd(2^L-1, 3^L-1) is always odd, we strip powers of 2 from each factor and multiply the 4 gcds.
static void strip2(mpz_class& x) {
    mp_bitcnt_t s = mpz_scan1(x.get_mpz_t(), 0);
    if (s > 0 && x != 0) mpz_fdiv_q_2exp(x.get_mpz_t(), x.get_mpz_t(), s);
}

int main() {
    unsigned long L;
    while (std::cin >> L) {
        if (L == 0) return 1;
        mpz_class g;
        if (L % 2 == 0) {
            unsigned long k = L / 2;
            mpz_class x, y;
            mpz_ui_pow_ui(x.get_mpz_t(), 2, k);
            mpz_ui_pow_ui(y.get_mpz_t(), 3, k);
            mpz_class xm = x - 1, xp = x + 1;
            mpz_class ym = y - 1, yp = y + 1;
            strip2(ym); strip2(yp);
            mpz_class g1, g2, g3, g4;
            mpz_gcd(g1.get_mpz_t(), xm.get_mpz_t(), ym.get_mpz_t());
            mpz_gcd(g2.get_mpz_t(), xm.get_mpz_t(), yp.get_mpz_t());
            mpz_gcd(g3.get_mpz_t(), xp.get_mpz_t(), ym.get_mpz_t());
            mpz_gcd(g4.get_mpz_t(), xp.get_mpz_t(), yp.get_mpz_t());
            g = g1 * g2 * g3 * g4;
        } else {
            mpz_class x, y;
            mpz_ui_pow_ui(x.get_mpz_t(), 2, L);
            mpz_ui_pow_ui(y.get_mpz_t(), 3, L);
            --x; --y;
            mpz_gcd(g.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
        }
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
