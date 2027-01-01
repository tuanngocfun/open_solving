#include <gmpxx.h>
#include <iostream>
#include <string>
#include <chrono>
int main() {
    unsigned long L;
    std::string expected_hex;
    while (std::cin >> L >> expected_hex) {
        auto t0=std::chrono::steady_clock::now();
        mpz_class a=1, b, low, hi, actual, expected;
        mpz_mul_2exp(a.get_mpz_t(),a.get_mpz_t(),L);
        a-=1;
        mpz_ui_pow_ui(b.get_mpz_t(),3,L);
        b-=1;
        // Exact reduction modulo 2^L - 1: b = low + hi*2^L, equivalent to low+hi.
        while(mpz_sizeinbase(b.get_mpz_t(),2)>L){
            mpz_fdiv_r_2exp(low.get_mpz_t(),b.get_mpz_t(),L);
            mpz_fdiv_q_2exp(hi.get_mpz_t(),b.get_mpz_t(),L);
            b=low+hi;
        }
        mpz_gcd(actual.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
        expected.set_str(expected_hex,16);
        double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        std::cout << L << ' ' << (actual==expected) << ' ' << mpz_sizeinbase(actual.get_mpz_t(),2) << ' ' << actual.get_str(16) << ' ' << secs << std::endl;
    }
}
