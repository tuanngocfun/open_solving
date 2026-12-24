// Exact GMP computation of one cyclotomic factor of G_{3L_0} = gcd(2^{3L_0} - 1, 3^{3L_0} - 1)
// where L = 3 * L_0 = 2^8 * 3^4 * M_other * k, gcd(M_other, 6) = 1.
// d = 2^a * 3^b * m with 0 <= a <= 8, 0 <= b <= 4, m | M_other.
//
// Coprime 3-split:
//   G_{3L_0} = G_{L_0} * F_1 * F_23   (up to primes dividing D = 2^8 * 3^4 * M_other,
//                                       restored via exact LTE min(v_p(2^L-1), v_p(3^L-1))).
//   mode = 1 (0 <= b <= 3): strip_D(gcd(|Phi_d(2^k)|, 3^{2L_0} + 3^{L_0} + 1)) -> F_1
//   mode = 2 (b == 4):      strip_D(gcd(|Phi_d(2^k)|, 3^{3L_0} - 1))           -> F_23
//   mode = 3 (0 <= b <= 3): strip_D(gcd(|Phi_d(2^k)|, 3^{L_0} - 1))            -> verify G_{L_0}
//
// CLI: gcd_3l_81 L M_other mode a b m [a b m ...]
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>

using Clock = std::chrono::steady_clock;
static double el(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

static std::map<unsigned long, std::vector<int>> cyc_cache;

static const std::vector<int>& cyc(unsigned long n) {
    auto it = cyc_cache.find(n);
    if (it != cyc_cache.end()) return it->second;

    std::vector<unsigned long> divs;
    for (unsigned long d = 1; d * d <= n; ++d) {
        if (n % d == 0) {
            divs.push_back(d);
            if (d * d != n) divs.push_back(n / d);
        }
    }
    std::sort(divs.begin(), divs.end());

    // Build x^n - 1 divided by Phi_d(x) for all proper divisors d | n.
    std::vector<int> num(n + 1, 0);
    num[0] = -1;
    num[n] = 1;
    for (unsigned long d : divs) {
        if (d == n) continue;
        const auto& pd = cyc(d);
        int dn = static_cast<int>(num.size()) - 1;
        int dm = static_cast<int>(pd.size()) - 1;
        std::vector<int> q(dn - dm + 1, 0);
        for (int i = dn; i >= dm; --i) {
            int c = num[i];
            if (c == 0) continue;
            q[i - dm] = c;
            for (int j = 0; j <= dm; ++j) {
                num[i - dm + j] -= c * pd[j];
            }
        }
        num = std::move(q);
    }
    auto res = cyc_cache.emplace(n, std::move(num));
    return res.first->second;
}

// Evaluate |Phi_{2^a * 3^b * m}(2^k)| exactly using bit shifts.
// gcd(m, 6) == 1.
static mpz_class eval_phi_2a_3b_m(int a, int b, unsigned long m, unsigned long k) {
    unsigned long base_n = (b == 0) ? m : (3UL * m);
    unsigned long shift_unit = k;
    if (a >= 1) shift_unit <<= (a - 1);
    for (int i = 1; i < b; ++i) shift_unit *= 3UL;
    bool flip_odd = (a >= 1);

    const auto& poly = cyc(base_n);
    mpz_class pos = 0, neg = 0, t;
    for (size_t i = 0; i < poly.size(); ++i) {
        int c = poly[i];
        if (c == 0) continue;
        if (flip_odd && (i & 1)) c = -c;
        mpz_set_ui(t.get_mpz_t(), static_cast<unsigned long>(std::abs(c)));
        mpz_mul_2exp(t.get_mpz_t(), t.get_mpz_t(), i * shift_unit);
        if (c > 0) pos += t;
        else neg += t;
    }
    mpz_class res = pos - neg;
    if (res < 0) res = -res;
    return res;
}

static mpz_class pow_mod_ui(const mpz_class& b, unsigned long e, const mpz_class& m) {
    mpz_class r = 1, x = b % m;
    while (e) {
        if (e & 1UL) r = (r * x) % m;
        e >>= 1;
        if (e) x = (x * x) % m;
    }
    return r;
}

static void strip_primes(mpz_class& n, unsigned long M) {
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
    if (argc < 7 || ((argc - 4) % 3 != 0)) {
        std::cerr << "Usage: gcd_3l_81 L M_other mode a b m [a b m ...]\n";
        return 1;
    }
    unsigned long L = std::strtoul(argv[1], nullptr, 10);
    unsigned long M_other = std::strtoul(argv[2], nullptr, 10);
    int mode = std::atoi(argv[3]);
    if (M_other == 0 || (M_other % 2 == 0) || (M_other % 3 == 0)) {
        std::cerr << "M_other must be coprime to 6\n";
        return 1;
    }
    unsigned long denom = 256UL * 81UL * M_other;
    if (L % denom != 0) {
        std::cerr << "L must be divisible by 256 * 81 * M_other = " << denom << "\n";
        return 1;
    }
    unsigned long k = L / denom;
    // L_0 = L / 3 = 256 * 27 * M_other * k
    unsigned long exp_L0 = 256UL * 27UL * M_other;

    mpz_class base3k;
    mpz_ui_pow_ui(base3k.get_mpz_t(), 3, k);

    for (int i = 4; i + 2 < argc; i += 3) {
        int a = std::atoi(argv[i]);
        int b = std::atoi(argv[i + 1]);
        unsigned long m = std::strtoul(argv[i + 2], nullptr, 10);
        if (a < 0 || a > 8 || b < 0 || b > 4 || m == 0 || (M_other % m != 0)) {
            std::cerr << "Invalid a=" << a << " b=" << b << " m=" << m << "\n";
            return 1;
        }
        auto t0 = Clock::now();
        mpz_class A = eval_phi_2a_3b_m(a, b, m, k);
        double t_eval = el(t0);
        size_t abits = mpz_sizeinbase(A.get_mpz_t(), 2);

        auto tp0 = Clock::now();
        mpz_class r = pow_mod_ui(base3k, exp_L0, A); // r = 3^{L_0} mod A
        mpz_class target;
        if (mode == 1) {
            // r^2 + r + 1 mod A
            mpz_class r2 = (r * r) % A;
            target = (r2 + r + 1) % A;
        } else if (mode == 2) {
            // r^3 - 1 mod A
            mpz_class r2 = (r * r) % A;
            target = (r2 * r) % A;
            if (target == 0) target = A - 1;
            else --target;
        } else {
            // r - 1 mod A
            target = (r == 0) ? (A - 1) : (r - 1);
        }
        double t_pw = el(tp0);
        // Free r before gcd to minimize peak RAM
        mpz_set_ui(r.get_mpz_t(), 0);

        auto tg0 = Clock::now();
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), target.get_mpz_t());
        strip_primes(g, 6UL * M_other);
        double t_gc = el(tg0);

        std::cout << L << " " << M_other << " " << mode << " "
                  << a << " " << b << " " << m << " " << g.get_str(16)
                  << " # abits=" << abits
                  << " gbits=" << mpz_sizeinbase(g.get_mpz_t(), 2)
                  << " t_eval=" << t_eval
                  << " t_pw=" << t_pw
                  << " t_gcd=" << t_gc
                  << " t_tot=" << (t_eval + t_pw + t_gc)
                  << std::endl;
    }
    return 0;
}
