// Compute one exact cyclotomic factor: strip_M(gcd(Phi_d(2^k), 3^L - 1))
// where L = M * k and d | M.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <chrono>
#include <cstdlib>
#include <algorithm>
#include <fstream>

using Clock = std::chrono::steady_clock;
double el(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

std::vector<int> cyc(int d) {
    std::vector<int> num(d + 1, 0);
    num[0] = -1;
    num[d] = 1;
    for (int m = 1; m < d; ++m) {
        if (d % m != 0) continue;
        auto pm = cyc(m);
        int dn = (int)num.size() - 1;
        int dm = (int)pm.size() - 1;
        std::vector<int> q(dn - dm + 1, 0);
        for (int i = dn; i >= dm; --i) {
            int c = num[i];
            if (c == 0) continue;
            q[i - dm] = c;
            for (int j = 0; j <= dm; ++j) {
                num[i - dm + j] -= c * pm[j];
            }
        }
        num = std::move(q);
    }
    return num;
}

mpz_class eval_phi(const std::vector<int>& p, unsigned long k) {
    mpz_class pos = 0, neg = 0, t;
    for (size_t i = 0; i < p.size(); ++i) {
        int c = p[i];
        if (c == 0) continue;
        mpz_set_ui(t.get_mpz_t(), std::abs(c));
        mpz_mul_2exp(t.get_mpz_t(), t.get_mpz_t(), i * k);
        if (c > 0) pos += t;
        else neg += t;
    }
    return pos - neg;
}

mpz_class pow_mod_ui(const mpz_class& b, unsigned long e, const mpz_class& m) {
    mpz_class r = 1, x = b % m;
    while (e) {
        if (e & 1) r = (r * x) % m;
        e >>= 1;
        if (e) x = (x * x) % m;
    }
    return r;
}

void strip_M(mpz_class& n, unsigned long M) {
    unsigned long tmp = M;
    for (unsigned long p = 2; p * p <= tmp; ++p) {
        if (tmp % p == 0) {
            while (mpz_divisible_ui_p(n.get_mpz_t(), p))
                mpz_divexact_ui(n.get_mpz_t(), n.get_mpz_t(), p);
            while (tmp % p == 0) tmp /= p;
        }
    }
    if (tmp > 1) {
        while (mpz_divisible_ui_p(n.get_mpz_t(), tmp))
            mpz_divexact_ui(n.get_mpz_t(), n.get_mpz_t(), tmp);
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: gcd_one L M d1 [d2 ...]\n";
        return 1;
    }
    unsigned long L = std::strtoul(argv[1], nullptr, 10);
    unsigned long M = std::strtoul(argv[2], nullptr, 10);
    if (L % M != 0) {
        std::cerr << "M must divide L\n";
        return 1;
    }
    unsigned long k = L / M;
    mpz_class base3k;
    mpz_ui_pow_ui(base3k.get_mpz_t(), 3, k);

    for (int i = 3; i < argc; ++i) {
        int d = std::atoi(argv[i]);
        if (M % d != 0) {
            std::cerr << "d must divide M\n";
            return 1;
        }
        auto t0 = Clock::now();
        mpz_class A = eval_phi(cyc(d), k);
        size_t abits = mpz_sizeinbase(A.get_mpz_t(), 2);
        mpz_class r = pow_mod_ui(base3k, M, A);
        if (r == 0) r = A - 1;
        else --r;
        double t_pw = el(t0);
        auto t1 = Clock::now();
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), r.get_mpz_t());
        strip_M(g, M);
        double t_gc = el(t1);
        std::cout << L << " " << M << " " << d << " " << g.get_str(16)
                  << " # abits=" << abits << " gbits=" << mpz_sizeinbase(g.get_mpz_t(), 2)
                  << " t_pw=" << t_pw << " t_gcd=" << t_gc << " t_tot=" << (t_pw + t_gc)
                  << std::endl;
    }
    return 0;
}
