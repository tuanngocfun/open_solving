#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <gmp.h>
#include <gmpxx.h>

namespace {

using u64 = uint64_t;
using u128 = __uint128_t;

u64 mul_mod64(u64 a, u64 b, u64 mod) {
    return static_cast<u64>((static_cast<u128>(a) * static_cast<u128>(b)) % mod);
}

u64 pow_mod64(u64 base, u64 exp, u64 mod) {
    u64 result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1ULL) result = mul_mod64(result, base, mod);
        base = mul_mod64(base, base, mod);
        exp >>= 1ULL;
    }
    return result;
}

u64 gcd64(u64 a, u64 b) {
    while (b != 0) {
        u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

u64 abs_diff64(u64 a, u64 b) {
    return a > b ? (a - b) : (b - a);
}

// Deterministic for all n < 3.317e24 (> 2^64) using the first 12 primes.
bool is_prime_det64(u64 n) {
    if (n < 2) return false;
    static constexpr u64 small_primes[] = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37
    };
    for (u64 p : small_primes) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) {
        d >>= 1ULL;
        ++s;
    }
    for (u64 a : small_primes) {
        if (a >= n) break;
        u64 x = pow_mod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mul_mod64(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

u64 brent_rho64(u64 n) {
    if ((n & 1ULL) == 0) return 2;
    if (n % 3ULL == 0) return 3;
    for (u64 c = 1; ; ++c) {
        u64 y = 2, r = 1, q = 1, g = 1, ys = 2, x = 2;
        constexpr u64 m = 128;
        while (g == 1) {
            x = y;
            for (u64 i = 0; i < r; ++i) {
                y = mul_mod64(y, y, n) + c;
                if (y >= n) y -= n;
            }
            u64 k = 0;
            while (k < r && g == 1) {
                ys = y;
                u64 limit = std::min(m, r - k);
                for (u64 i = 0; i < limit; ++i) {
                    y = mul_mod64(y, y, n) + c;
                    if (y >= n) y -= n;
                    u64 diff = abs_diff64(x, y);
                    q = mul_mod64(q, diff, n);
                }
                g = gcd64(q, n);
                k += limit;
            }
            r <<= 1ULL;
        }
        if (g == n) {
            do {
                ys = mul_mod64(ys, ys, n) + c;
                if (ys >= n) ys -= n;
                g = gcd64(abs_diff64(x, ys), n);
            } while (g == 1);
        }
        if (g != n) return g;
    }
}

void factor64(u64 n, std::vector<u64>& out) {
    if (n <= 1) return;
    if (is_prime_det64(n)) {
        out.push_back(n);
        return;
    }
    u64 d = brent_rho64(n);
    factor64(d, out);
    factor64(n / d, out);
}

// Deterministic 12-base Miller-Rabin for mpz_class (< 3.317e24).
// For n >= 3.317e24, falls back to mpz_probab_prime_p(n, 25) and sets *used_probabilistic = true.
bool is_prime_mpz(const mpz_class& n, bool* used_probabilistic) {
    if (n < 2) return false;
    if (mpz_fits_ulong_p(n.get_mpz_t())) {
        return is_prime_det64(static_cast<u64>(n.get_ui()));
    }
    static constexpr u64 bases[] = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37
    };
    for (u64 p : bases) {
        if (mpz_divisible_ui_p(n.get_mpz_t(), p)) {
            return (n == static_cast<unsigned long>(p));
        }
    }
    mpz_class d = n - 1;
    unsigned long s = 0;
    while (mpz_even_p(d.get_mpz_t())) {
        mpz_fdiv_q_2exp(d.get_mpz_t(), d.get_mpz_t(), 1);
        ++s;
    }
    mpz_class x, a_mpz, nm1 = n - 1;
    for (u64 a : bases) {
        a_mpz = static_cast<unsigned long>(a);
        mpz_powm(x.get_mpz_t(), a_mpz.get_mpz_t(), d.get_mpz_t(), n.get_mpz_t());
        if (x == 1 || x == nm1) continue;
        bool composite = true;
        for (unsigned long r = 1; r < s; ++r) {
            mpz_mul(x.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
            mpz_mod(x.get_mpz_t(), x.get_mpz_t(), n.get_mpz_t());
            if (x == nm1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    // Check if n < 3,317,044,064,679,887,385,961,981 (3.317044064679887385961981e24)
    static const mpz_class det_bound("3317044064679887385961981");
    if (n < det_bound) return true;
    if (used_probabilistic) *used_probabilistic = true;
    return mpz_probab_prime_p(n.get_mpz_t(), 25) > 0;
}

bool brent_rho_mpz(const mpz_class& n, mpz_class& factor_out, u64 max_steps) {
    if (mpz_even_p(n.get_mpz_t())) {
        factor_out = 2;
        return true;
    }
    mpz_class y, c, x, ys, q, g, diff;
    for (unsigned long c_val = 1; c_val <= 16; ++c_val) {
        c = c_val;
        y = 2;
        x = 2;
        ys = 2;
        q = 1;
        g = 1;
        u64 r = 1;
        u64 steps = 0;
        constexpr u64 m = 128;
        while (g == 1 && steps < max_steps) {
            x = y;
            for (u64 i = 0; i < r && steps < max_steps; ++i, ++steps) {
                mpz_mul(y.get_mpz_t(), y.get_mpz_t(), y.get_mpz_t());
                y += c;
                mpz_mod(y.get_mpz_t(), y.get_mpz_t(), n.get_mpz_t());
            }
            u64 k = 0;
            while (k < r && g == 1 && steps < max_steps) {
                ys = y;
                u64 limit = std::min(m, r - k);
                for (u64 i = 0; i < limit; ++i) {
                    mpz_mul(y.get_mpz_t(), y.get_mpz_t(), y.get_mpz_t());
                    y += c;
                    mpz_mod(y.get_mpz_t(), y.get_mpz_t(), n.get_mpz_t());
                    if (x > y) diff = x - y;
                    else diff = y - x;
                    mpz_mul(q.get_mpz_t(), q.get_mpz_t(), diff.get_mpz_t());
                    mpz_mod(q.get_mpz_t(), q.get_mpz_t(), n.get_mpz_t());
                }
                mpz_gcd(g.get_mpz_t(), q.get_mpz_t(), n.get_mpz_t());
                k += limit;
            }
            r <<= 1ULL;
        }
        if (g == n) {
            do {
                mpz_mul(ys.get_mpz_t(), ys.get_mpz_t(), ys.get_mpz_t());
                ys += c;
                mpz_mod(ys.get_mpz_t(), ys.get_mpz_t(), n.get_mpz_t());
                if (x > ys) diff = x - ys;
                else diff = ys - x;
                mpz_gcd(g.get_mpz_t(), diff.get_mpz_t(), n.get_mpz_t());
            } while (g == 1);
        }
        if (g > 1 && g < n) {
            factor_out = g;
            return true;
        }
    }
    return false;
}

struct BigCofactorLog {
    int d;
    size_t bits;
    std::string value;
    bool factored;
    bool used_prob_prime;
    std::vector<std::string> factors;
};

void factor_mpz(const mpz_class& n,
                std::vector<mpz_class>& out,
                std::vector<mpz_class>& unfactored,
                bool* used_prob_prime,
                u64 rho_max_steps = 500000) {
    if (n <= 1) return;
    if (mpz_fits_ulong_p(n.get_mpz_t())) {
        std::vector<u64> small_factors;
        factor64(static_cast<u64>(n.get_ui()), small_factors);
        for (u64 f : small_factors) out.emplace_back(static_cast<unsigned long>(f));
        return;
    }
    if (is_prime_mpz(n, used_prob_prime)) {
        out.push_back(n);
        return;
    }
    mpz_class d;
    if (brent_rho_mpz(n, d, rho_max_steps)) {
        factor_mpz(d, out, unfactored, used_prob_prime, rho_max_steps);
        factor_mpz(n / d, out, unfactored, used_prob_prime, rho_max_steps);
    } else {
        unfactored.push_back(n);
    }
}

std::vector<int> prime_divisors(int n) {
    std::vector<int> res;
    int x = n;
    for (int p = 2; p * p <= x; ++p) {
        if (x % p == 0) {
            res.push_back(p);
            while (x % p == 0) x /= p;
        }
    }
    if (x > 1) res.push_back(x);
    return res;
}

bool verify_joint_order(const mpz_class& p, int d, const std::vector<int>& pdivs) {
    mpz_class base2(2), base3(3), exp_mpz(d), r2, r3;
    mpz_powm(r2.get_mpz_t(), base2.get_mpz_t(), exp_mpz.get_mpz_t(), p.get_mpz_t());
    if (r2 != 1) return false;
    mpz_powm(r3.get_mpz_t(), base3.get_mpz_t(), exp_mpz.get_mpz_t(), p.get_mpz_t());
    if (r3 != 1) return false;
    for (int q : pdivs) {
        mpz_class sub(d / q);
        mpz_powm(r2.get_mpz_t(), base2.get_mpz_t(), sub.get_mpz_t(), p.get_mpz_t());
        mpz_powm(r3.get_mpz_t(), base3.get_mpz_t(), sub.get_mpz_t(), p.get_mpz_t());
        if (r2 == 1 && r3 == 1) return false;
    }
    return true;
}

struct CheckpointStats {
    int M = 0;
    size_t prime_count = 0;
    mpz_class max_p = 0;
    u64 valuations = 0;
    u64 prime_power_hits = 0;
    u64 unfactored_count = 0;
    u64 order_failures = 0;
    u64 post_strip_failures = 0;
    size_t max_raw_gcd_bits = 0;
    int max_raw_gcd_d = 0;
    size_t max_pre_new_residual_bits = 0;
    int max_pre_new_residual_d = 0;
    size_t max_post_strip_residual_bits = 0;
    int max_post_strip_residual_d = 0;
    double elapsed_sec = 0.0;
};

void print_checkpoint(const CheckpointStats& s) {
    std::cout << "CHECKPOINT M=" << s.M
              << " primes=" << s.prime_count
              << " max_p=" << s.max_p.get_str()
              << " valuations=" << s.valuations
              << " pp_hits=" << s.prime_power_hits
              << " unfactored=" << s.unfactored_count
              << " ord_fail=" << s.order_failures
              << " post_fail=" << s.post_strip_failures
              << " max_raw_bits=" << s.max_raw_gcd_bits << "@" << s.max_raw_gcd_d
              << " max_pre_new_bits=" << s.max_pre_new_residual_bits << "@" << s.max_pre_new_residual_d
              << " max_post_strip_bits=" << s.max_post_strip_residual_bits << "@" << s.max_post_strip_residual_d
              << " elapsed_s=" << s.elapsed_sec
              << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    int M = 100000;
    std::string out_tsv = "/tmp/track8_census_primes.tsv";
    std::string out_big = "/tmp/track8_big_cofactors.tsv";
    if (argc >= 2) M = std::stoi(argv[1]);
    if (argc >= 3) out_tsv = argv[2];
    if (argc >= 4) out_big = argv[3];

    std::set<int> checkpoints = {35000, 50000, 60000, 80000, 100000};
    checkpoints.insert(M);

    std::ofstream tsv(out_tsv);
    if (!tsv) {
        std::cerr << "Failed to open output TSV: " << out_tsv << "\n";
        return 1;
    }
    tsv << "d\tp\tmultiplicity\n";

    std::ofstream big_tsv(out_big);
    if (!big_tsv) {
        std::cerr << "Failed to open big cofactor log: " << out_big << "\n";
        return 1;
    }
    big_tsv << "d\tbits\tvalue\tfactored\tused_prob_prime\tfactors\n";

    auto t0 = std::chrono::steady_clock::now();

    // Precompute strict divisors? Better: store primes_by_order[d] and for each d
    // enumerate divisors or use a flat bucket sieve!
    // Using a sieve of known primes: for each newly found prime p of order d,
    // push (p) into strip_list[k*d] for k >= 2? That takes ~300k ints -> tiny (< 3 MB)!
    // Wait: using a flat bucket array avoids divisor enumeration altogether and handles >64-bit primes too.
    std::vector<std::vector<u64>> strip_small(static_cast<size_t>(M) + 1);
    std::vector<std::vector<mpz_class>> strip_big(static_cast<size_t>(M) + 1);

    mpz_class a, b, g, r;
    CheckpointStats st;
    std::vector<BigCofactorLog> big_logs;

    for (int d = 1; d <= M; ++d) {
        // Compute gcd(2^d - 1, 3^d - 1)
        mpz_ui_pow_ui(a.get_mpz_t(), 2, static_cast<unsigned long>(d));
        a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3, static_cast<unsigned long>(d));
        b -= 1;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());

        size_t raw_bits = mpz_sizeinbase(g.get_mpz_t(), 2);
        if (raw_bits > st.max_raw_gcd_bits) {
            st.max_raw_gcd_bits = raw_bits;
            st.max_raw_gcd_d = d;
        }

        r = g;

        // Strip all known primes of strict divisor order e | d, e < d
        auto& s_list = strip_small[static_cast<size_t>(d)];
        for (u64 p : s_list) {
            bool hit = false;
            while (mpz_divisible_ui_p(r.get_mpz_t(), static_cast<unsigned long>(p))) {
                mpz_divexact_ui(r.get_mpz_t(), r.get_mpz_t(), static_cast<unsigned long>(p));
                ++st.prime_power_hits;
                hit = true;
            }
            if (hit) ++st.valuations;
        }
        // Release memory of strip_small[d] once consumed
        {
            std::vector<u64>().swap(s_list);
        }

        auto& b_list = strip_big[static_cast<size_t>(d)];
        for (const mpz_class& p : b_list) {
            bool hit = false;
            while (mpz_divisible_p(r.get_mpz_t(), p.get_mpz_t())) {
                mpz_divexact(r.get_mpz_t(), r.get_mpz_t(), p.get_mpz_t());
                ++st.prime_power_hits;
                hit = true;
            }
            if (hit) ++st.valuations;
        }
        {
            std::vector<mpz_class>().swap(b_list);
        }

        size_t pre_new_bits = (r == 1) ? 0 : mpz_sizeinbase(r.get_mpz_t(), 2);
        if (pre_new_bits > st.max_pre_new_residual_bits) {
            st.max_pre_new_residual_bits = pre_new_bits;
            st.max_pre_new_residual_d = d;
        }

        if (r > 1) {
            bool big_cofactor = !mpz_fits_ulong_p(r.get_mpz_t());
            std::vector<mpz_class> factors;
            std::vector<mpz_class> unfactored;
            bool used_prob_prime = false;
            factor_mpz(r, factors, unfactored, &used_prob_prime);

            if (big_cofactor) {
                BigCofactorLog log;
                log.d = d;
                log.bits = pre_new_bits;
                log.value = r.get_str();
                log.factored = unfactored.empty();
                log.used_prob_prime = used_prob_prime;
                for (const auto& f : factors) log.factors.push_back(f.get_str());
                big_logs.push_back(log);

                big_tsv << log.d << "\t" << log.bits << "\t" << log.value << "\t"
                        << (log.factored ? 1 : 0) << "\t"
                        << (log.used_prob_prime ? 1 : 0) << "\t";
                for (size_t i = 0; i < log.factors.size(); ++i) {
                    if (i > 0) big_tsv << ",";
                    big_tsv << log.factors[i];
                }
                big_tsv << "\n";
                big_tsv.flush();
            }

            if (!unfactored.empty()) {
                st.unfactored_count += unfactored.size();
            }

            // Deduplicate and count multiplicities
            std::sort(factors.begin(), factors.end());
            std::vector<int> pdivs = prime_divisors(d);
            size_t i = 0;
            while (i < factors.size()) {
                const mpz_class& p = factors[i];
                size_t j = i + 1;
                while (j < factors.size() && factors[j] == p) ++j;
                int mult = static_cast<int>(j - i);
                i = j;

                if (!verify_joint_order(p, d, pdivs)) {
                    ++st.order_failures;
                    std::cerr << "ORDER FAILURE d=" << d << " p=" << p.get_str() << "\n";
                }

                // Strip p from r
                while (mpz_divisible_p(r.get_mpz_t(), p.get_mpz_t())) {
                    mpz_divexact(r.get_mpz_t(), r.get_mpz_t(), p.get_mpz_t());
                }

                // Update stats
                ++st.prime_count;
                if (p > st.max_p) st.max_p = p;
                ++st.valuations;
                st.prime_power_hits += static_cast<u64>(mult);

                tsv << d << "\t" << p.get_str() << "\t" << mult << "\n";

                // Schedule p for all strict multiples of d up to M
                if (mpz_fits_ulong_p(p.get_mpz_t())) {
                    u64 pv = static_cast<u64>(p.get_ui());
                    for (int mult_d = d + d; mult_d <= M; mult_d += d) {
                        strip_small[static_cast<size_t>(mult_d)].push_back(pv);
                    }
                } else {
                    for (int mult_d = d + d; mult_d <= M; mult_d += d) {
                        strip_big[static_cast<size_t>(mult_d)].push_back(p);
                    }
                }
            }
        }

        size_t post_strip_bits = (r == 1) ? 0 : mpz_sizeinbase(r.get_mpz_t(), 2);
        if (post_strip_bits > st.max_post_strip_residual_bits) {
            st.max_post_strip_residual_bits = post_strip_bits;
            st.max_post_strip_residual_d = d;
        }
        if (r != 1) {
            ++st.post_strip_failures;
        }

        if (checkpoints.count(d)) {
            auto now = std::chrono::steady_clock::now();
            st.M = d;
            st.elapsed_sec = std::chrono::duration<double>(now - t0).count();
            print_checkpoint(st);
        }
    }

    std::cout << "DONE. big_cofactors_gt64=" << big_logs.size() << std::endl;
    return 0;
}
