// Exact GMP computation of one cyclotomic factor of G_{2L_0} = gcd(2^{2L_0} - 1, 3^{2L_0} - 1)
// where L_2 = 2 * L_0 = 2^9 * M_odd * k, and d = 2^a * m with 0 <= a <= 9, m | M_odd.
// mode = 1: strip_{2*M_odd}(gcd(|Phi_d(2^k)|, 3^{L_0} + 1))   [for 0 <= a <= 8, giving F_1]
// mode = 2: strip_{2*M_odd}(gcd(|Phi_d(2^k)|, 3^{2L_0} - 1)) [for a == 9, giving F_23]
// mode = 3: strip_{2*M_odd}(gcd(|Phi_d(2^k)|, 3^{L_0} - 1))   [verification]
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <chrono>
#include <cstdlib>
#include <algorithm>
#include <cmath>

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

// Evaluate |Phi_{2^a * m}(2^k)| exactly using bit shifts.
// For a == 0: Phi_m(2^k).
// For a >= 1: |Phi_m(-2^{2^{a-1} * k})|.
mpz_class eval_phi_2a_m(int a, int m, unsigned long k) {
    auto poly = cyc(m);
    unsigned long shift_unit = (a == 0) ? k : (k << (a - 1));
    bool flip_odd = (a >= 1);
    mpz_class pos = 0, neg = 0, t;
    for (size_t i = 0; i < poly.size(); ++i) {
        int c = poly[i];
        if (c == 0) continue;
        if (flip_odd && (i & 1)) c = -c;
        mpz_set_ui(t.get_mpz_t(), std::abs(c));
        mpz_mul_2exp(t.get_mpz_t(), t.get_mpz_t(), i * shift_unit);
        if (c > 0) pos += t;
        else neg += t;
    }
    mpz_class res = pos - neg;
    if (res < 0) res = -res;
    return res;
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

void strip_primes(mpz_class& n, unsigned long M) {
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
    if (argc < 6) {
        std::cerr << "Usage: gcd_2l_512 L2 M_odd mode a m [a m ...]\n";
        return 1;
    }
    unsigned long L2 = std::strtoul(argv[1], nullptr, 10);
    unsigned long M_odd = std::strtoul(argv[2], nullptr, 10);
    int mode = std::atoi(argv[3]);
    unsigned long denom = 512UL * M_odd;
    if (L2 % denom != 0) {
        std::cerr << "L2 must be divisible by 512 * M_odd = " << denom << "\n";
        return 1;
    }
    unsigned long k = L2 / denom;
    // L0 = L2 / 2 = 256 * M_odd * k
    unsigned long exp_L0 = 256UL * M_odd;

    mpz_class base3k;
    mpz_ui_pow_ui(base3k.get_mpz_t(), 3, k);

    for (int i = 4; i + 1 < argc; i += 2) {
        int a = std::atoi(argv[i]);
        int m = std::atoi(argv[i + 1]);
        if (a < 0 || a > 9 || M_odd % m != 0) {
            std::cerr << "Invalid a=" << a << " m=" << m << "\n";
            return 1;
        }
        auto t0 = Clock::now();
        mpz_class A = eval_phi_2a_m(a, m, k);
        size_t abits = mpz_sizeinbase(A.get_mpz_t(), 2);
        mpz_class r = pow_mod_ui(base3k, exp_L0, A); // r = 3^{L_0} mod A
        mpz_class target;
        if (mode == 1) {
            target = (r + 1 == A) ? mpz_class(0) : (r + 1);
        } else if (mode == 2) {
            target = (r * r) % A;
            if (target == 0) target = A - 1;
            else --target;
        } else {
            target = (r == 0) ? (A - 1) : (r - 1);
        }
        double t_pw = el(t0);
        auto t1 = Clock::now();
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), target.get_mpz_t());
        strip_primes(g, 2UL * M_odd);
        double t_gc = el(t1);
        std::cout << L2 << " " << M_odd << " " << mode << " " << a << " " << m << " " << g.get_str(16)
                  << " # abits=" << abits << " gbits=" << mpz_sizeinbase(g.get_mpz_t(), 2)
                  << " t_pw=" << t_pw << " t_gcd=" << t_gc << " t_tot=" << (t_pw + t_gc)
                  << std::endl;
    }
    return 0;
}
