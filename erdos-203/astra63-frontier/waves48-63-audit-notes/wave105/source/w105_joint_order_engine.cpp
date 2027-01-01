#include <gmp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using u64 = uint64_t;
using i64 = int64_t;

constexpr int kN = 2000;
constexpr int kQMax = 5000000;
constexpr int kWords = (kN + 63) / 64;
constexpr u64 kL = 1057002999212160000ULL;

using Bits = std::array<u64, kWords>;

struct Fibre {
    Bits b{};
    int z = 0;
};

struct PrimePool5M {
    int p = 0;
    int o2 = 0;
    int o3 = 0;
    int o = 0;
    std::vector<Fibre> f;
    int mx = 0;
};

struct GlobalPrime {
    mpz_t p;
    int e = 0;
    int o2 = 0;
    int o3 = 0;
    std::string p_str;
    bool fits_u64 = false;
    u64 p_u64 = 0;
    std::vector<Fibre> f_grid1;
    int mx_grid1 = 0;
    std::vector<Fibre> f_40x50;
    int mx_40x50 = 0;

    GlobalPrime() { mpz_init(p); }
    ~GlobalPrime() { mpz_clear(p); }
    GlobalPrime(const GlobalPrime&) = delete;
    GlobalPrime& operator=(const GlobalPrime&) = delete;
    GlobalPrime(GlobalPrime&& other) noexcept : e(other.e), o2(other.o2), o3(other.o3),
                                                 p_str(std::move(other.p_str)),
                                                 fits_u64(other.fits_u64), p_u64(other.p_u64),
                                                 f_grid1(std::move(other.f_grid1)),
                                                 mx_grid1(other.mx_grid1),
                                                 f_40x50(std::move(other.f_40x50)),
                                                 mx_40x50(other.mx_40x50) {
        mpz_init_set(p, other.p);
    }
    GlobalPrime& operator=(GlobalPrime&& other) noexcept {
        if (this != &other) {
            mpz_set(p, other.p);
            e = other.e;
            o2 = other.o2;
            o3 = other.o3;
            p_str = std::move(other.p_str);
            fits_u64 = other.fits_u64;
            p_u64 = other.p_u64;
            f_grid1 = std::move(other.f_grid1);
            mx_grid1 = other.mx_grid1;
            f_40x50 = std::move(other.f_40x50);
            mx_40x50 = other.mx_40x50;
        }
        return *this;
    }
};

inline int pow_mod_int(int a, u64 n, int p) {
    u64 b = static_cast<u64>(a);
    u64 r = 1;
    while (n > 0) {
        if (n & 1ULL) {
            r = (r * b) % static_cast<u64>(p);
        }
        b = (b * b) % static_cast<u64>(p);
        n >>= 1;
    }
    return static_cast<int>(r);
}

inline int order_int(int a, int p, const std::vector<int>& spf) {
    int q = p - 1;
    int o = q;
    while (q > 1) {
        int d = spf[q];
        while (q % d == 0) {
            q /= d;
        }
        while (o % d == 0 && pow_mod_int(a, static_cast<u64>(o / d), p) == 1) {
            o /= d;
        }
    }
    return o;
}

inline __attribute__((target("popcnt"))) int intersection_pop(const Bits& a, const Bits& b) {
    int z = 0;
    for (int i = 0; i < kWords; ++i) {
        z += __builtin_popcountll(a[i] & b[i]);
    }
    return z;
}

inline __attribute__((target("popcnt"))) int popcount_bits(const Bits& a) {
    int z = 0;
    for (u64 x : a) {
        z += __builtin_popcountll(x);
    }
    return z;
}

inline __attribute__((target("popcnt"))) int residual_fibres(const std::vector<Fibre>& fvec, int mx, const Bits& rem) {
    if (mx <= 1) {
        return 1;
    }
    int best = 1;
    for (const auto& f : fvec) {
        if (f.z <= best) {
            break;
        }
        int c = intersection_pop(f.b, rem);
        if (c > best) {
            best = c;
        }
    }
    return best;
}

// Compute exact order of base (2 or 3) modulo prime p, knowing o | e.
int exact_order_dividing_e(unsigned long base, const mpz_t p, int e) {
    std::vector<int> pf;
    int tmp = e;
    for (int d = 2; d * d <= tmp; ++d) {
        if (tmp % d == 0) {
            pf.push_back(d);
            while (tmp % d == 0) {
                tmp /= d;
            }
        }
    }
    if (tmp > 1) {
        pf.push_back(tmp);
    }
    mpz_t b, res;
    mpz_init_set_ui(b, base);
    mpz_init(res);
    int o = e;
    for (int d : pf) {
        while (o % d == 0) {
            mpz_powm_ui(res, b, static_cast<unsigned long>(o / d), p);
            if (mpz_cmp_ui(res, 1) == 0) {
                o /= d;
            } else {
                break;
            }
        }
    }
    mpz_clear(b);
    mpz_clear(res);
    return o;
}

// Brent-Pollard rho using GMP
void pollard_brent(mpz_t out, const mpz_t n, unsigned long c_init) {
    if (mpz_divisible_ui_p(n, 2)) {
        mpz_set_ui(out, 2);
        return;
    }
    mpz_t y, c, m, g, r, q, x, ys, diff;
    mpz_inits(y, c, m, g, r, q, x, ys, diff, nullptr);

    mpz_set_ui(y, 2);
    mpz_set_ui(c, c_init);
    mpz_set_ui(m, 128);
    mpz_set_ui(g, 1);
    mpz_set_ui(r, 1);
    mpz_set_ui(q, 1);

    while (mpz_cmp_ui(g, 1) == 0) {
        mpz_set(x, y);
        unsigned long r_ul = mpz_get_ui(r);
        for (unsigned long i = 0; i < r_ul; ++i) {
            mpz_mul(y, y, y);
            mpz_add(y, y, c);
            mpz_mod(y, y, n);
        }
        unsigned long k = 0;
        while (k < r_ul && mpz_cmp_ui(g, 1) == 0) {
            mpz_set(ys, y);
            unsigned long lim = std::min<unsigned long>(128, r_ul - k);
            for (unsigned long i = 0; i < lim; ++i) {
                mpz_mul(y, y, y);
                mpz_add(y, y, c);
                mpz_mod(y, y, n);
                mpz_sub(diff, x, y);
                mpz_abs(diff, diff);
                mpz_mul(q, q, diff);
                mpz_mod(q, q, n);
            }
            mpz_gcd(g, q, n);
            k += lim;
        }
        mpz_mul_2exp(r, r, 1);
    }

    if (mpz_cmp(g, n) == 0) {
        do {
            mpz_mul(ys, ys, ys);
            mpz_add(ys, ys, c);
            mpz_mod(ys, ys, n);
            mpz_sub(diff, x, ys);
            mpz_abs(diff, diff);
            mpz_gcd(g, diff, n);
        } while (mpz_cmp_ui(g, 1) == 0);
    }

    mpz_set(out, g);
    mpz_clears(y, c, m, g, r, q, x, ys, diff, nullptr);
}

void factor_rec(mpz_t n, std::vector<std::string>& out_primes) {
    if (mpz_cmp_ui(n, 1) <= 0) {
        return;
    }
    if (mpz_probab_prime_p(n, 30) > 0) {
        char* s = mpz_get_str(nullptr, 10, n);
        out_primes.emplace_back(s);
        std::free(s);
        return;
    }
    mpz_t d;
    mpz_init(d);
    unsigned long c = 1;
    do {
        pollard_brent(d, n, c);
        ++c;
    } while (mpz_cmp(d, n) == 0 || mpz_cmp_ui(d, 1) == 0);

    mpz_t q;
    mpz_init(q);
    mpz_divexact(q, n, d);
    factor_rec(d, out_primes);
    factor_rec(q, out_primes);
    mpz_clear(d);
    mpz_clear(q);
}

// Compute fibres for either grid_1x1(2000) (rows=45, cols=45) or 40x50 (rows=40, cols=50)
void build_fibres_mpz(const mpz_t p, int cols, int max_a, int max_b,
                      std::vector<Fibre>& out_f, int& out_mx, bool keep_singletons) {
    out_f.clear();
    out_mx = 0;

    // If p > 2^max_a * 3^max_b, every point is distinct => singleton!
    // Use bit-length bound: max_a + ceil(max_b * log2(3)) < 116 for max_a=44, max_b=49.
    // Exact check: p > 2^max_a * 3^max_b
    mpz_t max_val;
    mpz_init_set_ui(max_val, 1);
    mpz_mul_2exp(max_val, max_val, static_cast<unsigned long>(max_a));
    mpz_t pow3;
    mpz_init(pow3);
    mpz_ui_pow_ui(pow3, 3, static_cast<unsigned long>(max_b));
    mpz_mul(max_val, max_val, pow3);
    mpz_clear(pow3);

    if (mpz_cmp(p, max_val) > 0 && !keep_singletons) {
        mpz_clear(max_val);
        out_mx = 1;
        return;
    }
    mpz_clear(max_val);

    if (mpz_fits_ulong_p(p)) {
        u64 pu = mpz_get_ui(p);
        std::vector<u64> v2(max_a + 1, 1), v3(max_b + 1, 1);
        for (int j = 1; j <= max_a; ++j) {
            v2[j] = (static_cast<unsigned __int128>(v2[j - 1]) * 2ULL) % pu;
        }
        for (int j = 1; j <= max_b; ++j) {
            v3[j] = (static_cast<unsigned __int128>(v3[j - 1]) * 3ULL) % pu;
        }
        std::unordered_map<u64, Fibre> fibres;
        fibres.reserve(kN);
        for (int i = 0; i < kN; ++i) {
            int a = i / cols;
            int b = i % cols;
            u64 r = (static_cast<unsigned __int128>(v2[a]) * v3[b]) % pu;
            auto& f = fibres[r];
            f.b[i / 64] |= (1ULL << (i % 64));
            f.z++;
        }
        for (auto& kv : fibres) {
            if (kv.second.z > out_mx) {
                out_mx = kv.second.z;
            }
            if (kv.second.z > 1 || keep_singletons) {
                out_f.push_back(kv.second);
            }
        }
    } else {
        std::vector<mpz_t> v2(max_a + 1), v3(max_b + 1);
        for (int j = 0; j <= max_a; ++j) {
            mpz_init(v2[j]);
        }
        for (int j = 0; j <= max_b; ++j) {
            mpz_init(v3[j]);
        }
        mpz_set_ui(v2[0], 1);
        mpz_set_ui(v3[0], 1);
        for (int j = 1; j <= max_a; ++j) {
            mpz_mul_ui(v2[j], v2[j - 1], 2);
            mpz_mod(v2[j], v2[j], p);
        }
        for (int j = 1; j <= max_b; ++j) {
            mpz_mul_ui(v3[j], v3[j - 1], 3);
            mpz_mod(v3[j], v3[j], p);
        }
        mpz_t r;
        mpz_init(r);
        std::unordered_map<std::string, Fibre> fibres;
        fibres.reserve(kN);
        for (int i = 0; i < kN; ++i) {
            int a = i / cols;
            int b = i % cols;
            mpz_mul(r, v2[a], v3[b]);
            mpz_mod(r, r, p);
            char* s = mpz_get_str(nullptr, 16, r);
            auto& f = fibres[s];
            std::free(s);
            f.b[i / 64] |= (1ULL << (i % 64));
            f.z++;
        }
        for (auto& kv : fibres) {
            if (kv.second.z > out_mx) {
                out_mx = kv.second.z;
            }
            if (kv.second.z > 1 || keep_singletons) {
                out_f.push_back(kv.second);
            }
        }
        mpz_clear(r);
        for (int j = 0; j <= max_a; ++j) {
            mpz_clear(v2[j]);
        }
        for (int j = 0; j <= max_b; ++j) {
            mpz_clear(v3[j]);
        }
    }

    std::sort(out_f.begin(), out_f.end(),
              [](const Fibre& x, const Fibre& y) { return x.z > y.z; });
}

std::vector<Bits> build_center_unions(const std::vector<const std::vector<Fibre>*>& center_fibres) {
    std::vector<Bits> unions(1);
    for (const auto* fvec : center_fibres) {
        std::vector<Bits> out;
        out.reserve(unions.size() * (fvec->size() + 1));
        for (const auto& u : unions) {
            out.push_back(u);
            for (const auto& f : *fvec) {
                Bits w{};
                for (int i = 0; i < kWords; ++i) {
                    w[i] = u[i] | f.b[i];
                }
                out.push_back(w);
            }
        }
        unions.swap(out);
    }
    return unions;
}

std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char ch : s) {
        if (ch == '"' || ch == '\\') {
            out.push_back('\\');
        }
        out.push_back(ch);
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    std::string tsv_path;
    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if (arg == "--tsv" && i + 1 < argc) {
            tsv_path = argv[++i];
        }
    }

    auto t0 = std::chrono::steady_clock::now();

    // =========================================================================
    // PART 1: Exact 5M cutoff reconciliation (Q in {100k, 500k, 1M, 2M, 5M})
    // =========================================================================
    std::vector<int> spf(kQMax + 1, 0);
    for (int i = 2; i <= kQMax; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if (i <= kQMax / i) {
                for (int j = i * i; j <= kQMax; j += i) {
                    if (!spf[j]) {
                        spf[j] = i;
                    }
                }
            }
        }
    }

    std::vector<PrimePool5M> pools5m;
    pools5m.reserve(2300);
    std::vector<std::tuple<int, int, int, int>> got5m;
    got5m.reserve(2300);

    // Precompute power tables only as needed; track primes <= 5M with L-dividing order
    std::vector<int> r_to_idx;
    std::vector<int> r_stamp;
    std::vector<int> r_pos;
    int stamp = 0;

    for (int p = 5; p <= kQMax; ++p) {
        if (spf[p] == p && pow_mod_int(2, kL, p) == 1 && pow_mod_int(3, kL, p) == 1) {
            int o2 = order_int(2, p, spf);
            int o3 = order_int(3, p, spf);
            int o = std::lcm(o2, o3);
            got5m.emplace_back(p, o2, o3, o);
            PrimePool5M item;
            item.p = p;
            item.o2 = o2;
            item.o3 = o3;
            item.o = o;

            if (p > 2000000) {
                // Fast collision check for large primes using direct open-address hash
                std::array<int, 45> v2{}, v3{};
                v2[0] = 1;
                v3[0] = 1;
                for (int j = 1; j < 45; ++j) {
                    v2[j] = static_cast<int>((2LL * v2[j - 1]) % p);
                    v3[j] = static_cast<int>((3LL * v3[j - 1]) % p);
                }
                std::unordered_map<int, Fibre> fibres;
                fibres.reserve(kN);
                for (int i = 0; i < kN; ++i) {
                    int r = static_cast<int>((static_cast<u64>(v2[i / 45]) * static_cast<u64>(v3[i % 45])) % static_cast<u64>(p));
                    auto& f = fibres[r];
                    f.b[i / 64] |= (1ULL << (i % 64));
                    f.z++;
                }
                for (auto& kv : fibres) {
                    if (kv.second.z > item.mx) {
                        item.mx = kv.second.z;
                    }
                    if (kv.second.z > 1) {
                        item.f.push_back(kv.second);
                    }
                }
            } else {
                // Flat direct-indexed table for p <= 2M (zero hash overhead)
                if (static_cast<int>(r_stamp.size()) < p) {
                    r_stamp.resize(p, 0);
                    r_pos.resize(p, -1);
                }
                ++stamp;
                std::array<int, 45> v2{}, v3{};
                v2[0] = 1;
                v3[0] = 1;
                for (int j = 1; j < 45; ++j) {
                    v2[j] = static_cast<int>((2LL * v2[j - 1]) % p);
                    v3[j] = static_cast<int>((3LL * v3[j - 1]) % p);
                }
                std::vector<Fibre> tmp_f;
                tmp_f.reserve(std::min(p, kN));
                for (int i = 0; i < kN; ++i) {
                    int r = static_cast<int>((static_cast<u64>(v2[i / 45]) * static_cast<u64>(v3[i % 45])) % static_cast<u64>(p));
                    if (r_stamp[r] != stamp) {
                        r_stamp[r] = stamp;
                        r_pos[r] = static_cast<int>(tmp_f.size());
                        Fibre nf;
                        nf.b[i / 64] |= (1ULL << (i % 64));
                        nf.z = 1;
                        tmp_f.push_back(nf);
                    } else {
                        auto& f = tmp_f[r_pos[r]];
                        f.b[i / 64] |= (1ULL << (i % 64));
                        f.z++;
                    }
                }
                for (auto& f : tmp_f) {
                    if (f.z > item.mx) {
                        item.mx = f.z;
                    }
                    if (f.z > 1 || p <= 13) {
                        item.f.push_back(f);
                    }
                }
            }
            std::sort(item.f.begin(), item.f.end(),
                      [](const Fibre& x, const Fibre& y) { return x.z > y.z; });
            pools5m.push_back(std::move(item));
        }
    }

    auto t_sieve = std::chrono::steady_clock::now();
    (void)t_sieve;

    bool tsv_checked = false;
    bool tsv_exact_match = false;
    std::size_t tsv_expected_size = 0;
    if (!tsv_path.empty()) {
        std::ifstream fin(tsv_path);
        if (fin) {
            tsv_checked = true;
            std::string hdr;
            std::getline(fin, hdr);
            std::vector<std::tuple<int, int, int, int>> expected;
            int p, a, b, c;
            while (fin >> p >> a >> b >> c) {
                expected.emplace_back(p, a, b, c);
            }
            tsv_expected_size = expected.size();
            tsv_exact_match = (got5m == expected);
        }
    }

    std::vector<const std::vector<Fibre>*> c5m;
    for (int j = 0; j < 4; ++j) {
        c5m.push_back(&pools5m[j].f);
    }
    auto unions5m = build_center_unions(c5m);

    const std::array<int, 5> cutoffs = {100000, 500000, 1000000, 2000000, 5000000};
    std::array<int, 7> H5m{}, B5m{}, SZ5m{}, SING5m{}, MAXST5m{}, SING_NONCENTER{};
    B5m.fill(-1);
    std::vector<std::pair<std::size_t, uint8_t>> heavy5m;
    heavy5m.reserve(400);
    for (std::size_t i = 0; i < pools5m.size(); ++i) {
        const auto& pp = pools5m[i];
        uint8_t mask = 0;
        for (int j = 0; j < 7; ++j) {
            bool in_case = (j < 5) ? (pp.p <= cutoffs[j]) : (pp.o <= (j == 5 ? 100 : 200));
            if (in_case) {
                H5m[j] += pp.mx;
                SZ5m[j]++;
                if (pp.mx == 1) {
                    SING5m[j]++;
                    if (i >= 4) {
                        SING_NONCENTER[j]++;
                    }
                }
                mask |= static_cast<uint8_t>(1U << j);
            }
        }
        if (i >= 4 && pp.mx > 1) {
            heavy5m.emplace_back(i, mask);
        }
    }

    const u64 tail_mask = (1ULL << (kN % 64)) - 1ULL;
    for (const auto& u : unions5m) {
        Bits rem{};
        for (int i = 0; i < kWords; ++i) {
            rem[i] = ~u[i];
        }
        rem[kWords - 1] &= tail_mask;
        int us = popcount_bits(u);
        std::array<int, 7> val{};
        for (int j = 0; j < 7; ++j) {
            val[j] = us + SING_NONCENTER[j];
        }
        for (const auto& hm : heavy5m) {
            const auto& pp = pools5m[hm.first];
            int r = residual_fibres(pp.f, pp.mx, rem);
            uint8_t mask = hm.second;
            for (int j = 0; j < 7; ++j) {
                if (mask & (1U << j)) {
                    val[j] += r;
                }
            }
        }
        for (int j = 0; j < 7; ++j) {
            if (val[j] > B5m[j]) {
                B5m[j] = val[j];
                MAXST5m[j] = 1;
            } else if (val[j] == B5m[j]) {
                MAXST5m[j]++;
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double t_5m_sec = std::chrono::duration<double>(t1 - t0).count();

    // =========================================================================
    // PART 2: Exact Global Prime Census for joint_order(p) <= 300
    // =========================================================================
    constexpr int kMaxE = 300;
    std::vector<GlobalPrime> global_primes;
    // Map prime decimal string -> index (for deduplication if ever needed)
    std::unordered_map<std::string, std::size_t> seen_prime;
    // Track primes by exact order e for fast cofactor stripping
    std::vector<std::vector<std::size_t>> primes_of_order(kMaxE + 1);

    mpz_t two_e, three_e, g, h, tmp_p;
    mpz_inits(two_e, three_e, g, h, tmp_p, nullptr);

    // Precompute small primes <= 100000 for fast trial division of h
    std::vector<int> small_primes;
    for (int i = 5; i <= 100000; ++i) {
        if (spf[i] == i) {
            small_primes.push_back(i);
        }
    }

    bool all_products_verified = true;
    for (int e = 1; e <= kMaxE; ++e) {
        mpz_ui_pow_ui(two_e, 2, static_cast<unsigned long>(e));
        mpz_sub_ui(two_e, two_e, 1);
        mpz_ui_pow_ui(three_e, 3, static_cast<unsigned long>(e));
        mpz_sub_ui(three_e, three_e, 1);
        mpz_gcd(g, two_e, three_e);
        if (mpz_cmp_ui(g, 1) == 0) {
            continue;
        }
        mpz_set(h, g);
        // Strip out all primes with exact order d | e, d < e
        for (int d = 1; d < e; ++d) {
            if (e % d != 0) {
                continue;
            }
            for (std::size_t idx : primes_of_order[d]) {
                const mpz_t& q = global_primes[idx].p;
                while (mpz_divisible_p(h, q)) {
                    mpz_divexact(h, h, q);
                }
            }
        }
        if (mpz_cmp_ui(h, 1) == 0) {
            continue;
        }

        // Factor remaining cofactor h (all prime factors have exact joint order e)
        std::vector<std::string> found_str;
        for (int sp : small_primes) {
            if (mpz_cmp_ui(h, 1) == 0) {
                break;
            }
            if (static_cast<u64>(sp) * static_cast<u64>(sp) > mpz_get_d(h) + 1.0 && mpz_fits_ulong_p(h)) {
                break;
            }
            if (mpz_divisible_ui_p(h, static_cast<unsigned long>(sp))) {
                found_str.push_back(std::to_string(sp));
                while (mpz_divisible_ui_p(h, static_cast<unsigned long>(sp))) {
                    mpz_divexact_ui(h, h, static_cast<unsigned long>(sp));
                }
            }
        }
        if (mpz_cmp_ui(h, 1) > 0) {
            factor_rec(h, found_str);
        }

        // Deduplicate & verify exact primality and exact joint order
        std::sort(found_str.begin(), found_str.end());
        found_str.erase(std::unique(found_str.begin(), found_str.end()), found_str.end());

        // Verify g is composed solely of primes from divisors d | e
        mpz_t chk;
        mpz_init_set(chk, g);
        for (int d = 1; d < e; ++d) {
            if (e % d != 0) {
                continue;
            }
            for (std::size_t idx : primes_of_order[d]) {
                while (mpz_divisible_p(chk, global_primes[idx].p)) {
                    mpz_divexact(chk, chk, global_primes[idx].p);
                }
            }
        }
        for (const auto& s : found_str) {
            mpz_set_str(tmp_p, s.c_str(), 10);
            if (mpz_probab_prime_p(tmp_p, 30) == 0) {
                all_products_verified = false;
            }
            while (mpz_divisible_p(chk, tmp_p)) {
                mpz_divexact(chk, chk, tmp_p);
            }
            if (seen_prime.count(s) == 0) {
                int o2 = exact_order_dividing_e(2, tmp_p, e);
                int o3 = exact_order_dividing_e(3, tmp_p, e);
                int lj = std::lcm(o2, o3);
                if (lj != e) {
                    all_products_verified = false;
                }
                GlobalPrime gp;
                mpz_set(gp.p, tmp_p);
                gp.e = lj;
                gp.o2 = o2;
                gp.o3 = o3;
                gp.p_str = s;
                gp.fits_u64 = (mpz_sizeinbase(tmp_p, 2) <= 64);
                gp.p_u64 = gp.fits_u64 ? static_cast<u64>(mpz_get_ui(tmp_p)) : 0;
                bool keep_sing = (gp.fits_u64 && (gp.p_u64 == 5 || gp.p_u64 == 7 || gp.p_u64 == 11 || gp.p_u64 == 13));
                build_fibres_mpz(gp.p, 45, 44, 44, gp.f_grid1, gp.mx_grid1, keep_sing);
                build_fibres_mpz(gp.p, 50, 39, 49, gp.f_40x50, gp.mx_40x50, keep_sing);
                std::size_t idx = global_primes.size();
                seen_prime[s] = idx;
                primes_of_order[e].push_back(idx);
                global_primes.push_back(std::move(gp));
            }
        }
        if (mpz_cmp_ui(chk, 1) != 0) {
            all_products_verified = false;
        }
        mpz_clear(chk);
    }

    mpz_clears(two_e, three_e, g, h, tmp_p, nullptr);

    auto t2 = std::chrono::steady_clock::now();
    double t_census_sec = std::chrono::duration<double>(t2 - t1).count();

    // Sort global_primes by (e, p)
    std::vector<std::size_t> order_idx(global_primes.size());
    std::iota(order_idx.begin(), order_idx.end(), 0);
    std::sort(order_idx.begin(), order_idx.end(), [&](std::size_t a, std::size_t b) {
        if (global_primes[a].e != global_primes[b].e) {
            return global_primes[a].e < global_primes[b].e;
        }
        return mpz_cmp(global_primes[a].p, global_primes[b].p) < 0;
    });

    // Identify center indices {5, 7, 11, 13}
    std::vector<std::size_t> center_indices;
    for (u64 cp : {5ULL, 7ULL, 11ULL, 13ULL}) {
        auto it = seen_prime.find(std::to_string(cp));
        if (it == seen_prime.end()) {
            std::cerr << "Missing center prime " << cp << "\n";
            return 2;
        }
        center_indices.push_back(it->second);
    }

    auto is_center = [&](std::size_t idx) {
        for (std::size_t c : center_indices) {
            if (idx == c) {
                return true;
            }
        }
        return false;
    };

    std::vector<const std::vector<Fibre>*> cg1, c40;
    for (std::size_t c : center_indices) {
        cg1.push_back(&global_primes[c].f_grid1);
        c40.push_back(&global_primes[c].f_40x50);
    }
    auto unions_g1 = build_center_unions(cg1);
    auto unions_40 = build_center_unions(c40);

    // Evaluate B_direct(ord <= M) for every M in 12..300 in ONE pass over unions!
    // Since each prime p with e(p) = e contributes identically for all M >= e,
    // prefix sum over e gives all 289 thresholds simultaneously.
    constexpr int kMinM = 12;
    std::array<int, kMaxE + 1> B_g1{}, B_40{}, MAXST_g1{}, MAXST_40{}, H_g1{}, H_40{}, CNT_M{}, SING_g1{}, SING_40{};
    B_g1.fill(-1);
    B_40.fill(-1);

    for (const auto& gp : global_primes) {
        for (int m = std::max(kMinM, gp.e); m <= kMaxE; ++m) {
            CNT_M[m]++;
            H_g1[m] += gp.mx_grid1;
            H_40[m] += gp.mx_40x50;
            if (gp.mx_grid1 == 1) {
                SING_g1[m]++;
            }
            if (gp.mx_40x50 == 1) {
                SING_40[m]++;
            }
        }
    }

    // Separate non-center primes with mx > 1 from singletons (mx == 1)
    std::vector<std::size_t> heavy_g1, heavy_40;
    std::array<int, kMaxE + 1> sing_pref_g1{}, sing_pref_40{};
    for (std::size_t idx : order_idx) {
        if (is_center(idx)) {
            continue;
        }
        const auto& gp = global_primes[idx];
        if (gp.mx_grid1 > 1) {
            heavy_g1.push_back(idx);
        } else {
            sing_pref_g1[gp.e]++;
        }
        if (gp.mx_40x50 > 1) {
            heavy_40.push_back(idx);
        } else {
            sing_pref_40[gp.e]++;
        }
    }
    for (int m = 1; m <= kMaxE; ++m) {
        sing_pref_g1[m] += sing_pref_g1[m - 1];
        sing_pref_40[m] += sing_pref_40[m - 1];
    }

    // Sweep grid_1x1(2000)
    for (const auto& u : unions_g1) {
        Bits rem{};
        for (int i = 0; i < kWords; ++i) {
            rem[i] = ~u[i];
        }
        rem[kWords - 1] &= tail_mask;
        int us = popcount_bits(u);
        std::array<int, kMaxE + 1> add{};
        for (std::size_t idx : heavy_g1) {
            const auto& gp = global_primes[idx];
            add[gp.e] += residual_fibres(gp.f_grid1, gp.mx_grid1, rem);
        }
        int running = us;
        for (int m = 0; m <= kMaxE; ++m) {
            running += add[m];
            if (m >= kMinM) {
                int v = running + sing_pref_g1[m];
                if (v > B_g1[m]) {
                    B_g1[m] = v;
                    MAXST_g1[m] = 1;
                } else if (v == B_g1[m]) {
                    MAXST_g1[m]++;
                }
            }
        }
    }

    // Sweep 40x50
    for (const auto& u : unions_40) {
        Bits rem{};
        for (int i = 0; i < kWords; ++i) {
            rem[i] = ~u[i];
        }
        rem[kWords - 1] &= tail_mask;
        int us = popcount_bits(u);
        std::array<int, kMaxE + 1> add{};
        for (std::size_t idx : heavy_40) {
            const auto& gp = global_primes[idx];
            add[gp.e] += residual_fibres(gp.f_40x50, gp.mx_40x50, rem);
        }
        int running = us;
        for (int m = 0; m <= kMaxE; ++m) {
            running += add[m];
            if (m >= kMinM) {
                int v = running + sing_pref_40[m];
                if (v > B_40[m]) {
                    B_40[m] = v;
                    MAXST_40[m] = 1;
                } else if (v == B_40[m]) {
                    MAXST_40[m]++;
                }
            }
        }
    }

    auto t3 = std::chrono::steady_clock::now();
    double t_sweep_sec = std::chrono::duration<double>(t3 - t2).count();
    double t_total_sec = std::chrono::duration<double>(t3 - t0).count();

    int m_crit_g1 = -1, m_crit_40 = -1;
    for (int m = kMinM; m <= kMaxE; ++m) {
        if (m_crit_g1 == -1 && B_g1[m] >= kN) {
            m_crit_g1 = m;
        }
        if (m_crit_40 == -1 && B_40[m] >= kN) {
            m_crit_40 = m;
        }
    }

    const std::vector<int> report_ms = {60, 80, 100, 120, 140, 160, 180, 200, 240, 300};

    // Emit clean JSON to stdout
    std::cout << "{\n";
    std::cout << "  \"timing_sec\": {\n";
    std::cout << "    \"reconciliation_5m\": " << t_5m_sec << ",\n";
    std::cout << "    \"global_census_300\": " << t_census_sec << ",\n";
    std::cout << "    \"global_sweep_300\": " << t_sweep_sec << ",\n";
    std::cout << "    \"total\": " << t_total_sec << "\n";
    std::cout << "  },\n";
    std::cout << "  \"tsv_verification\": {\n";
    std::cout << "    \"checked\": " << (tsv_checked ? "true" : "false") << ",\n";
    std::cout << "    \"exact_match\": " << (tsv_exact_match ? "true" : "false") << ",\n";
    std::cout << "    \"expected_count\": " << tsv_expected_size << ",\n";
    std::cout << "    \"computed_count\": " << got5m.size() << "\n";
    std::cout << "  },\n";
    std::cout << "  \"reconciliation_5m\": {\n";
    std::cout << "    \"center_states\": " << unions5m.size() << ",\n";
    std::cout << "    \"cases\": [\n";
    for (int j = 0; j < 7; ++j) {
        std::string label = (j < 5) ? ("Q<=" + std::to_string(cutoffs[j]))
                                    : (j == 5 ? "ord<=100_L" : "ord<=200_L");
        std::cout << "      {\"label\": \"" << label << "\", \"population\": " << SZ5m[j]
                  << ", \"singleton\": " << SING5m[j] << ", \"H\": " << H5m[j]
                  << ", \"B\": " << B5m[j] << ", \"maximizers\": " << MAXST5m[j]
                  << ", \"strict_excluded\": " << (B5m[j] < kN ? "true" : "false") << "}"
                  << (j < 6 ? "," : "") << "\n";
    }
    std::cout << "    ]\n";
    std::cout << "  },\n";
    std::cout << "  \"global_census\": {\n";
    std::cout << "    \"max_order\": " << kMaxE << ",\n";
    std::cout << "    \"total_primes\": " << global_primes.size() << ",\n";
    std::cout << "    \"all_products_and_orders_verified\": " << (all_products_verified ? "true" : "false") << ",\n";
    std::cout << "    \"center_states_grid1\": " << unions_g1.size() << ",\n";
    std::cout << "    \"center_states_40x50\": " << unions_40.size() << ",\n";
    std::cout << "    \"M_crit_grid_1x1_2000\": " << m_crit_g1 << ",\n";
    std::cout << "    \"M_crit_40x50\": " << m_crit_40 << ",\n";
    std::cout << "    \"m_crit_bracket_grid1\": [\n";
    if (m_crit_g1 > kMinM) {
        for (int m = m_crit_g1 - 2; m <= m_crit_g1 + 2 && m <= kMaxE; ++m) {
            std::cout << "      {\"M\": " << m << ", \"primes\": " << CNT_M[m]
                      << ", \"B_grid1\": " << B_g1[m] << ", \"B_40x50\": " << B_40[m] << "}"
                      << (m < m_crit_g1 + 2 && m < kMaxE ? "," : "") << "\n";
        }
    }
    std::cout << "    ],\n";
    std::cout << "    \"m_crit_bracket_40x50\": [\n";
    if (m_crit_40 > kMinM) {
        for (int m = m_crit_40 - 2; m <= m_crit_40 + 2 && m <= kMaxE; ++m) {
            std::cout << "      {\"M\": " << m << ", \"primes\": " << CNT_M[m]
                      << ", \"B_grid1\": " << B_g1[m] << ", \"B_40x50\": " << B_40[m] << "}"
                      << (m < m_crit_40 + 2 && m < kMaxE ? "," : "") << "\n";
        }
    }
    std::cout << "    ],\n";
    std::cout << "    \"snapshots\": [\n";
    for (std::size_t i = 0; i < report_ms.size(); ++i) {
        int m = report_ms[i];
        std::cout << "      {\"M\": " << m
                  << ", \"primes\": " << CNT_M[m]
                  << ", \"grid_1x1_2000\": {\"H\": " << H_g1[m]
                  << ", \"B\": " << B_g1[m]
                  << ", \"singleton\": " << SING_g1[m]
                  << ", \"maximizers\": " << MAXST_g1[m]
                  << ", \"strict_excluded\": " << (B_g1[m] < kN ? "true" : "false") << "}"
                  << ", \"grid_40x50\": {\"H\": " << H_40[m]
                  << ", \"B\": " << B_40[m]
                  << ", \"singleton\": " << SING_40[m]
                  << ", \"maximizers\": " << MAXST_40[m]
                  << ", \"strict_excluded\": " << (B_40[m] < kN ? "true" : "false") << "}"
                  << "}" << (i + 1 < report_ms.size() ? "," : "") << "\n";
    }
    std::cout << "    ],\n";
    std::cout << "    \"primes\": [\n";
    for (std::size_t i = 0; i < order_idx.size(); ++i) {
        const auto& gp = global_primes[order_idx[i]];
        std::cout << "      {\"p\": \"" << json_escape(gp.p_str)
                  << "\", \"e\": " << gp.e
                  << ", \"o2\": " << gp.o2
                  << ", \"o3\": " << gp.o3
                  << ", \"mx_grid1\": " << gp.mx_grid1
                  << ", \"mx_40x50\": " << gp.mx_40x50 << "}"
                  << (i + 1 < order_idx.size() ? "," : "") << "\n";
    }
    std::cout << "    ]\n";
    std::cout << "  }\n";
    std::cout << "}\n";

    return 0;
}
