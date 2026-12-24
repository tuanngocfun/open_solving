// Exact GMP computation of cyclotomic split factors for G_{3*L0} = gcd(2^{3*L0}-1, 3^{3*L0}-1)
// where L0 = 2^8 * 3^3 * 5^4 * 7 * 11 * 13 = 4,324,320,000 (or any multiple of 27*D2 / D3).
//
// Identity (verified for all n with 2|n, including 3|n):
//   G_{3*L0} = strip_{210}(G_{L0}) * F2 * F3 * LTE_{210}(3*L0)
// where:
//   F2 = strip_{210}(gcd(2^{2*L0} + 2^{L0} + 1, 3^{3*L0} - 1))
//      = prod_{d | D2} strip_{210}(gcd(Phi_{3^{r+1} * d}(2^{k2}), 3^{3*L0} - 1))
//        with r = v_3(L0), 3 ∤ D2, k2 = L0 / (3^r * D2).
//        Note: Phi_{3^{r+1} * d}(X) = Phi_{3*d}(X^{3^r}) = Phi_d(X^{3^{r+1}}) / Phi_d(X^{3^r}).
//   F3 = strip_{210}(gcd(2^{L0} - 1, 3^{2*L0} + 3^{L0} + 1))
//      = prod_{d | D3} strip_{210}(gcd(Phi_d(2^{k3}), 3^{2*L0} + 3^{L0} + 1))
//        with D3 | L0, k3 = L0 / D3.
//
// Usage:
//   gcd_3l F2 L0 r D2 d1 [d2 ...]
//   gcd_3l F3 L0 D3 d1 [d2 ...]
//
// Output per d (flush immediately):
//   <mode> <L0> <D> <d> <hex_g> # abits=<...> gbits=<...> t_eval=<...> t_pw=<...> t_gcd=<...> t_tot=<...>
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <map>
#include <string>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <algorithm>

using Clock = std::chrono::steady_clock;
static inline double el(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

static std::map<unsigned long, std::vector<int>> cyc_cache;

static const std::vector<int>& cyc(unsigned long d) {
    auto it = cyc_cache.find(d);
    if (it != cyc_cache.end()) return it->second;

    // Collect proper divisors of d
    std::vector<unsigned long> divs;
    for (unsigned long i = 1; i * i <= d; ++i) {
        if (d % i == 0) {
            if (i < d) divs.push_back(i);
            unsigned long j = d / i;
            if (j != i && j < d) divs.push_back(j);
        }
    }
    std::sort(divs.begin(), divs.end());

    // Start with x^d - 1
    std::vector<int> num(d + 1, 0);
    num[0] = -1;
    num[d] = 1;

    for (unsigned long m : divs) {
        const auto& pm = cyc(m);
        size_t dn = num.size() - 1;
        size_t dm = pm.size() - 1;
        std::vector<int> q(dn - dm + 1, 0);
        for (size_t ii = dn + 1; ii-- > dm; ) {
            int c = num[ii];
            if (c == 0) continue;
            size_t shift = ii - dm;
            q[shift] = c;
            for (size_t j = 0; j <= dm; ++j) {
                num[shift + j] -= c * pm[j];
            }
        }
        num = std::move(q);
    }
    return cyc_cache.emplace(d, std::move(num)).first->second;
}

static mpz_class eval_phi_pow2(unsigned long d, unsigned long shift_unit) {
    const auto& poly = cyc(d);
    mpz_class pos = 0, neg = 0, t;
    for (size_t i = 0; i < poly.size(); ++i) {
        int c = poly[i];
        if (c == 0) continue;
        mpz_set_ui(t.get_mpz_t(), static_cast<unsigned long>(std::abs(c)));
        mpz_mul_2exp(t.get_mpz_t(), t.get_mpz_t(), i * shift_unit);
        if (c > 0) pos += t;
        else neg += t;
    }
    mpz_class res = pos - neg;
    if (res < 0) res = -res;
    return res;
}

// Evaluate Phi_d(2^{3*s}) / Phi_d(2^s) for 3 ∤ d, exact division.
static mpz_class eval_phi_3d_pow2(unsigned long d, unsigned long s) {
    mpz_class num = eval_phi_pow2(d, 3 * s);
    mpz_class den = eval_phi_pow2(d, s);
    mpz_class res;
    mpz_divexact(res.get_mpz_t(), num.get_mpz_t(), den.get_mpz_t());
    if (res < 0) res = -res;
    return res;
}

static void strip_210(mpz_class& n) {
    static const unsigned long primes[4] = {2, 3, 5, 7};
    for (unsigned long p : primes) {
        while (mpz_divisible_ui_p(n.get_mpz_t(), p)) {
            mpz_divexact_ui(n.get_mpz_t(), n.get_mpz_t(), p);
        }
    }
}

static mpz_class pow_mod_ui(const mpz_class& b, unsigned long e, const mpz_class& m) {
    mpz_class r = 1, x = b % m;
    while (e) {
        if (e & 1) r = (r * x) % m;
        e >>= 1;
        if (e) x = (x * x) % m;
    }
    return r;
}

static unsigned long ul_pow(unsigned long b, unsigned int e) {
    unsigned long r = 1;
    while (e--) r *= b;
    return r;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage:\n"
                  << "  gcd_3l F2 L0 r D2 d1 [d2 ...]\n"
                  << "  gcd_3l F3 L0 D3 d1 [d2 ...]\n";
        return 1;
    }
    std::string mode = argv[1];
    unsigned long L0 = std::strtoul(argv[2], nullptr, 10);

    if (mode == "F2") {
        if (argc < 6) {
            std::cerr << "F2 needs: L0 r D2 d1 [d2 ...]\n";
            return 1;
        }
        unsigned int r_exp = static_cast<unsigned int>(std::strtoul(argv[3], nullptr, 10));
        unsigned long D2 = std::strtoul(argv[4], nullptr, 10);
        if (D2 % 3 == 0) {
            std::cerr << "D2 must not be divisible by 3\n";
            return 1;
        }
        unsigned long p3r = ul_pow(3, r_exp);
        if (L0 % (p3r * D2) != 0) {
            std::cerr << "L0 must be divisible by 3^r * D2 = " << (p3r * D2) << "\n";
            return 1;
        }
        unsigned long k2 = L0 / (p3r * D2);
        unsigned long s = p3r * k2; // = L0 / D2
        // Compute base = 3^s; then base^{D2} = 3^{L0}
        mpz_class base3s;
        mpz_ui_pow_ui(base3s.get_mpz_t(), 3, s);

        for (int i = 5; i < argc; ++i) {
            unsigned long d = std::strtoul(argv[i], nullptr, 10);
            if (D2 % d != 0) {
                std::cerr << "d=" << d << " does not divide D2=" << D2 << "\n";
                return 1;
            }
            auto t0 = Clock::now();
            mpz_class A = eval_phi_3d_pow2(d, s);
            size_t abits = mpz_sizeinbase(A.get_mpz_t(), 2);
            double t_eval = el(t0);

            auto t1 = Clock::now();
            mpz_class r_val = pow_mod_ui(base3s, D2, A); // 3^{L0} mod A
            // target = 3^{3*L0} - 1 mod A = r_val^3 - 1 mod A
            mpz_class r2 = (r_val * r_val) % A;
            mpz_class target = (r2 * r_val) % A;
            if (target == 0) target = A - 1;
            else --target;
            double t_pw = el(t1);

            auto t2 = Clock::now();
            mpz_class g;
            mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), target.get_mpz_t());
            strip_210(g);
            double t_gcd = el(t2);

            std::cout << "F2 " << L0 << " " << D2 << " " << d << " " << g.get_str(16)
                      << " # abits=" << abits
                      << " gbits=" << mpz_sizeinbase(g.get_mpz_t(), 2)
                      << " t_eval=" << t_eval
                      << " t_pw=" << t_pw
                      << " t_gcd=" << t_gcd
                      << " t_tot=" << (t_eval + t_pw + t_gcd)
                      << std::endl;
        }
    } else if (mode == "F3") {
        unsigned long D3 = std::strtoul(argv[3], nullptr, 10);
        if (L0 % D3 != 0) {
            std::cerr << "L0 must be divisible by D3=" << D3 << "\n";
            return 1;
        }
        unsigned long k3 = L0 / D3;
        // Compute base = 3^{k3}; then base^{D3} = 3^{L0}
        mpz_class base3k;
        mpz_ui_pow_ui(base3k.get_mpz_t(), 3, k3);

        for (int i = 4; i < argc; ++i) {
            unsigned long d = std::strtoul(argv[i], nullptr, 10);
            if (D3 % d != 0) {
                std::cerr << "d=" << d << " does not divide D3=" << D3 << "\n";
                return 1;
            }
            auto t0 = Clock::now();
            mpz_class A = eval_phi_pow2(d, k3);
            size_t abits = mpz_sizeinbase(A.get_mpz_t(), 2);
            double t_eval = el(t0);

            auto t1 = Clock::now();
            mpz_class r_val = pow_mod_ui(base3k, D3, A); // 3^{L0} mod A
            // target = 3^{2*L0} + 3^{L0} + 1 mod A = r_val^2 + r_val + 1 mod A
            mpz_class target = (r_val * r_val + r_val + 1) % A;
            double t_pw = el(t1);

            auto t2 = Clock::now();
            mpz_class g;
            mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), target.get_mpz_t());
            strip_210(g);
            double t_gcd = el(t2);

            std::cout << "F3 " << L0 << " " << D3 << " " << d << " " << g.get_str(16)
                      << " # abits=" << abits
                      << " gbits=" << mpz_sizeinbase(g.get_mpz_t(), 2)
                      << " t_eval=" << t_eval
                      << " t_pw=" << t_pw
                      << " t_gcd=" << t_gcd
                      << " t_tot=" << (t_eval + t_pw + t_gcd)
                      << std::endl;
        }
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
