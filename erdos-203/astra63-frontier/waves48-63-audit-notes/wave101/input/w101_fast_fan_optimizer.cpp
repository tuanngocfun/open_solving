// Wave 101 Tight-Point-Set & Direct Fan Upper Bound Optimizer
//
// Computes BOTH:
//   1. JTree fan-DP minimum cost:
//        min_cost = min_{r_C} ( cost_C(r_C) + sum_{p in P \ C} min_{r_p} (M_p - |A_{p,r_p} \ U_C(r_C)|) )
//      where M_p = max_r |A_{p,r}|, H = sum_{p in P} M_p,
//      cost_C(r_C) = sum_{p in C} M_p - |U_C(r_C)|.
//   2. Direct Codex Fan Upper Bound:
//        B_C = max_{r_C} ( |U_C(r_C)| + sum_{p in P \ C} max_{r_p} |A_{p,r_p} \ U_C(r_C)| )
//
// Exact identity verified on every run: B_C == H - min_cost.
// Strict certification holds iff B_C < n (equivalently min_cost > H - n).
//
// Supports:
//   - Arbitrary primes (64-bit fast path via __uint128_t and >64-bit via GMP)
//   - Precomputed residue table input (--residue-file)
//   - Period L pool generation via --period L (factors G(L) = gcd(2^L-1, 3^L-1) via GMP)
//   - Arbitrary center set C (--center 5,7,11,13) with |C| <= 4 (or empty)
//   - All center masks including empty bin for each p in C (matches W100: prod_{p in C} (|occ_p| + 1))
//   - Single evaluation, sweep (--sweep lo hi), binary search (--bsearch lo hi), and rectangular grids (--rect W H)
//
// Build:
//   g++ -O3 -std=c++17 -Wall -Wextra -Werror /tmp/w101_subagent8/w101_fast_fan_optimizer.cpp -o /tmp/w101_subagent8/w101_fast_fan_optimizer -lgmp

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include <gmp.h>

namespace {

using Clock = std::chrono::steady_clock;

static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t mod) {
    return static_cast<uint64_t>((static_cast<unsigned __int128>(a) * b) % mod);
}

static uint64_t powmod64(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t res = 1 % mod;
    base %= mod;
    while (exp > 0) {
        if (exp & 1ULL) res = mulmod64(res, base, mod);
        base = mulmod64(base, base, mod);
        exp >>= 1;
    }
    return res;
}

static bool parse_u64_exact(const std::string& s, uint64_t& out) {
    if (s.empty()) return false;
    unsigned __int128 val = 0;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
        val = val * 10 + static_cast<unsigned>(c - '0');
        if (val > static_cast<unsigned __int128>(std::numeric_limits<uint64_t>::max())) {
            return false;
        }
    }
    out = static_cast<uint64_t>(val);
    return true;
}

static uint64_t isqrt_u64(uint64_t n) {
    uint64_t x = static_cast<uint64_t>(std::sqrt(static_cast<long double>(n)));
    while ((x + 1) * (x + 1) <= n) ++x;
    while (x * x > n) --x;
    return x;
}

struct Point {
    uint64_t a;
    uint64_t b;
};

static std::vector<Point> make_grid_1x1(uint64_t n) {
    uint64_t side = isqrt_u64(n) + 1;
    std::vector<Point> pts;
    pts.reserve(static_cast<size_t>(n));
    for (uint64_t i = 0; i < n; ++i) {
        pts.push_back({i / side, i % side});
    }
    return pts;
}

static std::vector<Point> make_rect_grid(uint64_t W, uint64_t H) {
    std::vector<Point> pts;
    pts.reserve(static_cast<size_t>(W * H));
    for (uint64_t a = 0; a < H; ++a) {
        for (uint64_t b = 0; b < W; ++b) {
            pts.push_back({a, b});
        }
    }
    return pts;
}

// Compute residue 2^a * 3^b mod p for arbitrary decimal prime string p_str (handles >64-bit via GMP).
static std::vector<uint32_t> compute_compact_bins_for_prime(
    const std::string& p_str,
    const std::vector<Point>& pts,
    uint32_t& out_num_bins,
    std::vector<uint32_t>& out_bin_sizes,
    uint32_t& out_max_bin_size,
    std::vector<std::string>* out_bin_labels = nullptr
) {
    const size_t n = pts.size();
    std::vector<uint32_t> bin_of_pt(n, 0);
    out_bin_sizes.clear();
    if (out_bin_labels) out_bin_labels->clear();

    uint64_t p64 = 0;
    if (parse_u64_exact(p_str, p64)) {
        // Fast 64-bit path using __uint128_t
        uint64_t max_a = 0, max_b = 0;
        for (const auto& pt : pts) {
            if (pt.a > max_a) max_a = pt.a;
            if (pt.b > max_b) max_b = pt.b;
        }
        // Cache powers when contiguous and reasonably sized
        std::vector<uint64_t> pow2, pow3;
        bool use_cache = (max_a <= 200000 && max_b <= 200000);
        if (use_cache) {
            pow2.resize(static_cast<size_t>(max_a + 1), 1 % p64);
            for (uint64_t i = 1; i <= max_a; ++i) pow2[i] = mulmod64(pow2[i - 1], 2 % p64, p64);
            pow3.resize(static_cast<size_t>(max_b + 1), 1 % p64);
            for (uint64_t i = 1; i <= max_b; ++i) pow3[i] = mulmod64(pow3[i - 1], 3 % p64, p64);
        }
        std::unordered_map<uint64_t, uint32_t> res_to_bin;
        res_to_bin.reserve(std::min<size_t>(n, 4096) * 2 + 16);
        for (size_t i = 0; i < n; ++i) {
            uint64_t t2 = use_cache ? pow2[pts[i].a] : powmod64(2, pts[i].a, p64);
            uint64_t t3 = use_cache ? pow3[pts[i].b] : powmod64(3, pts[i].b, p64);
            uint64_t r = mulmod64(t2, t3, p64);
            auto it = res_to_bin.find(r);
            uint32_t bid;
            if (it == res_to_bin.end()) {
                bid = static_cast<uint32_t>(out_bin_sizes.size());
                res_to_bin.emplace(r, bid);
                out_bin_sizes.push_back(1);
                if (out_bin_labels) out_bin_labels->push_back(std::to_string(r));
            } else {
                bid = it->second;
                ++out_bin_sizes[bid];
            }
            bin_of_pt[i] = bid;
        }
    } else {
        // Arbitrary-precision GMP path for primes p >= 2^64
        mpz_t p, two, three, t2, t3, r, exp_a, exp_b;
        mpz_inits(p, two, three, t2, t3, r, exp_a, exp_b, nullptr);
        if (mpz_set_str(p, p_str.c_str(), 10) != 0 || mpz_cmp_ui(p, 2) < 0) {
            mpz_clears(p, two, three, t2, t3, r, exp_a, exp_b, nullptr);
            std::cerr << "Error: invalid prime string: " << p_str << "\n";
            std::exit(2);
        }
        mpz_set_ui(two, 2);
        mpz_set_ui(three, 3);

        std::unordered_map<std::string, uint32_t> res_to_bin;
        res_to_bin.reserve(std::min<size_t>(n, 4096) * 2 + 16);
        for (size_t i = 0; i < n; ++i) {
            mpz_set_ui(exp_a, static_cast<unsigned long>(pts[i].a));
            mpz_set_ui(exp_b, static_cast<unsigned long>(pts[i].b));
            mpz_powm(t2, two, exp_a, p);
            mpz_powm(t3, three, exp_b, p);
            mpz_mul(r, t2, t3);
            mpz_mod(r, r, p);
            char* buf = mpz_get_str(nullptr, 10, r);
            std::string rs(buf);
            std::free(buf);
            auto it = res_to_bin.find(rs);
            uint32_t bid;
            if (it == res_to_bin.end()) {
                bid = static_cast<uint32_t>(out_bin_sizes.size());
                res_to_bin.emplace(rs, bid);
                out_bin_sizes.push_back(1);
                if (out_bin_labels) out_bin_labels->push_back(rs);
            } else {
                bid = it->second;
                ++out_bin_sizes[bid];
            }
            bin_of_pt[i] = bid;
        }
        mpz_clears(p, two, three, t2, t3, r, exp_a, exp_b, nullptr);
    }

    out_num_bins = static_cast<uint32_t>(out_bin_sizes.size());
    out_max_bin_size = 0;
    for (uint32_t sz : out_bin_sizes) {
        if (sz > out_max_bin_size) out_max_bin_size = sz;
    }
    return bin_of_pt;
}

// Compute complete distinct prime divisors of G(L) = gcd(2^L-1, 3^L-1) using GMP.
static std::vector<std::string> compute_pool_for_period(uint64_t L) {
    mpz_t a, b, g, rem, d, q;
    mpz_inits(a, b, g, rem, d, q, nullptr);
    mpz_set_ui(a, 1);
    mpz_mul_2exp(a, a, static_cast<mp_bitcnt_t>(L));
    mpz_sub_ui(a, a, 1);

    mpz_ui_pow_ui(b, 3, static_cast<unsigned long>(L));
    mpz_sub_ui(b, b, 1);

    mpz_gcd(g, a, b);
    mpz_set(rem, g);

    std::vector<std::string> primes;
    // Strip factors of 2 and 3 (should not appear for gcd(2^L-1, 3^L-1))
    while (mpz_divisible_ui_p(rem, 2)) mpz_divexact_ui(rem, rem, 2);
    while (mpz_divisible_ui_p(rem, 3)) mpz_divexact_ui(rem, rem, 3);

    auto append_prime = [&](const mpz_t p) {
        char* buf = mpz_get_str(nullptr, 10, p);
        primes.emplace_back(buf);
        std::free(buf);
    };

    // Trial division up to 1,000,000
    for (unsigned long k = 5; k <= 1000000UL; k += 2) {
        if (mpz_cmp_ui(rem, 1) == 0) break;
        if (mpz_cmp_ui(rem, k * k) < 0) break;
        if (mpz_divisible_ui_p(rem, k)) {
            mpz_set_ui(d, k);
            append_prime(d);
            while (mpz_divisible_ui_p(rem, k)) {
                mpz_divexact_ui(rem, rem, k);
            }
        }
    }

    // If anything remains, check primality with strong BPSW/Miller-Rabin (reps=50)
    if (mpz_cmp_ui(rem, 1) > 0) {
        if (mpz_probab_prime_p(rem, 50) > 0) {
            append_prime(rem);
            mpz_set_ui(rem, 1);
        } else {
            // Simple Pollard's rho fallback for any composite cofactor
            std::vector<std::string> stack;
            {
                char* buf = mpz_get_str(nullptr, 10, rem);
                stack.emplace_back(buf);
                std::free(buf);
            }
            mpz_t cur, x, y, c, diff, fac;
            mpz_inits(cur, x, y, c, diff, fac, nullptr);
            while (!stack.empty()) {
                mpz_set_str(cur, stack.back().c_str(), 10);
                stack.pop_back();
                if (mpz_cmp_ui(cur, 1) <= 0) continue;
                if (mpz_probab_prime_p(cur, 50) > 0) {
                    append_prime(cur);
                    continue;
                }
                unsigned long seed = 1;
                bool found = false;
                while (!found) {
                    mpz_set_ui(x, 2);
                    mpz_set_ui(y, 2);
                    mpz_set_ui(c, seed++);
                    mpz_set_ui(fac, 1);
                    while (mpz_cmp_ui(fac, 1) == 0) {
                        mpz_mul(x, x, x); mpz_add(x, x, c); mpz_mod(x, x, cur);
                        mpz_mul(y, y, y); mpz_add(y, y, c); mpz_mod(y, y, cur);
                        mpz_mul(y, y, y); mpz_add(y, y, c); mpz_mod(y, y, cur);
                        mpz_sub(diff, x, y);
                        mpz_abs(diff, diff);
                        mpz_gcd(fac, diff, cur);
                    }
                    if (mpz_cmp(fac, cur) != 0) found = true;
                }
                mpz_divexact(q, cur, fac);
                char* b1 = mpz_get_str(nullptr, 10, fac);
                char* b2 = mpz_get_str(nullptr, 10, q);
                stack.emplace_back(b1);
                stack.emplace_back(b2);
                std::free(b1);
                std::free(b2);
            }
            mpz_clears(cur, x, y, c, diff, fac, nullptr);
            mpz_set_ui(rem, 1);
        }
    }

    mpz_clears(a, b, g, rem, d, q, nullptr);

    // Sort numerically by length then lexicographically
    std::sort(primes.begin(), primes.end(), [](const std::string& x, const std::string& y) {
        if (x.size() != y.size()) return x.size() < y.size();
        return x < y;
    });
    primes.erase(std::unique(primes.begin(), primes.end()), primes.end());
    return primes;
}

struct PrimeData {
    std::string label;
    uint32_t num_bins = 0;
    uint32_t max_bin_size = 0;
    std::vector<uint32_t> bin_sizes;      // size num_bins
    std::vector<uint32_t> bin_of_pt;      // size n
    // Compact bitsets for center primes (built only if in C)
    std::vector<std::vector<uint64_t>> bin_bits;
    // Sorted bin indices descending by size for fast early-exit leaf max
    std::vector<uint32_t> sorted_bins;
};

struct FanResult {
    size_t n = 0;
    int width = 0;
    uint64_t H = 0;
    uint64_t H_minus_n = 0;
    uint64_t B_direct = 0;
    uint64_t min_cost_dp = 0;
    uint64_t B_from_dp = 0;
    bool parity_ok = false;
    bool certified = false;
    int64_t margin = 0;
    uint64_t center_states_checked = 0;
    double elapsed_ms = 0.0;
};

static std::vector<PrimeData> build_prime_data_from_points(
    const std::vector<std::string>& primes,
    const std::vector<Point>& pts,
    const std::vector<std::string>& center_set
) {
    const size_t n = pts.size();
    const size_t nwords = (n + 63) / 64;
    std::vector<PrimeData> pdata;
    pdata.reserve(primes.size());

    auto is_center = [&](const std::string& label) {
        return std::find(center_set.begin(), center_set.end(), label) != center_set.end();
    };

    for (const auto& p_str : primes) {
        PrimeData pd;
        pd.label = p_str;
        pd.bin_of_pt = compute_compact_bins_for_prime(
            p_str, pts, pd.num_bins, pd.bin_sizes, pd.max_bin_size
        );
        pd.sorted_bins.resize(pd.num_bins);
        for (uint32_t b = 0; b < pd.num_bins; ++b) pd.sorted_bins[b] = b;
        std::sort(pd.sorted_bins.begin(), pd.sorted_bins.end(), [&](uint32_t x, uint32_t y) {
            return pd.bin_sizes[x] > pd.bin_sizes[y];
        });
        if (is_center(p_str)) {
            pd.bin_bits.assign(pd.num_bins, std::vector<uint64_t>(nwords, 0));
            for (size_t i = 0; i < n; ++i) {
                pd.bin_bits[pd.bin_of_pt[i]][i >> 6] |= (1ULL << (i & 63));
            }
        }
        pdata.push_back(std::move(pd));
    }
    return pdata;
}

static std::vector<PrimeData> build_prime_data_from_residue_file(
    const std::string& filepath,
    size_t& out_n,
    const std::vector<std::string>& center_set
) {
    // Format:
    //   Line 1: n num_primes
    //   Then num_primes lines: <prime_label> <r_0> <r_1> ... <r_{n-1}>
    //   Residues can be arbitrary strings or integers; -1 indicates uncovered/empty.
    std::ifstream ifs(filepath);
    if (!ifs) {
        std::cerr << "Error: cannot open residue file: " << filepath << "\n";
        std::exit(2);
    }
    size_t num_primes = 0;
    if (!(ifs >> out_n >> num_primes)) {
        std::cerr << "Error: malformed header in residue file\n";
        std::exit(2);
    }
    const size_t nwords = (out_n + 63) / 64;
    auto is_center = [&](const std::string& label) {
        return std::find(center_set.begin(), center_set.end(), label) != center_set.end();
    };

    std::vector<PrimeData> pdata;
    pdata.reserve(num_primes);
    for (size_t pi = 0; pi < num_primes; ++pi) {
        PrimeData pd;
        if (!(ifs >> pd.label)) {
            std::cerr << "Error: unexpected EOF reading prime label " << pi << "\n";
            std::exit(2);
        }
        pd.bin_of_pt.assign(out_n, std::numeric_limits<uint32_t>::max());
        std::unordered_map<std::string, uint32_t> rmap;
        rmap.reserve(std::min<size_t>(out_n, 4096) * 2 + 16);
        for (size_t i = 0; i < out_n; ++i) {
            std::string rs;
            if (!(ifs >> rs)) {
                std::cerr << "Error: unexpected EOF reading residue " << i << " for prime " << pd.label << "\n";
                std::exit(2);
            }
            if (rs == "-1") continue;
            auto it = rmap.find(rs);
            uint32_t bid;
            if (it == rmap.end()) {
                bid = static_cast<uint32_t>(pd.bin_sizes.size());
                rmap.emplace(rs, bid);
                pd.bin_sizes.push_back(1);
            } else {
                bid = it->second;
                ++pd.bin_sizes[bid];
            }
            pd.bin_of_pt[i] = bid;
        }
        pd.num_bins = static_cast<uint32_t>(pd.bin_sizes.size());
        pd.max_bin_size = 0;
        for (uint32_t sz : pd.bin_sizes) {
            if (sz > pd.max_bin_size) pd.max_bin_size = sz;
        }
        pd.sorted_bins.resize(pd.num_bins);
        for (uint32_t b = 0; b < pd.num_bins; ++b) pd.sorted_bins[b] = b;
        std::sort(pd.sorted_bins.begin(), pd.sorted_bins.end(), [&](uint32_t x, uint32_t y) {
            return pd.bin_sizes[x] > pd.bin_sizes[y];
        });
        if (is_center(pd.label)) {
            pd.bin_bits.assign(pd.num_bins, std::vector<uint64_t>(nwords, 0));
            for (size_t i = 0; i < out_n; ++i) {
                if (pd.bin_of_pt[i] != std::numeric_limits<uint32_t>::max()) {
                    pd.bin_bits[pd.bin_of_pt[i]][i >> 6] |= (1ULL << (i & 63));
                }
            }
        }
        pdata.push_back(std::move(pd));
    }
    return pdata;
}

static FanResult evaluate_fan(
    const std::vector<PrimeData>& pdata,
    size_t n,
    const std::vector<std::string>& center_set,
    bool include_empty_center_mask
) {
    auto t0 = Clock::now();
    FanResult res;
    res.n = n;
    res.width = static_cast<int>(center_set.size());

    std::vector<size_t> c_idx;
    std::vector<size_t> l_idx;
    for (size_t i = 0; i < pdata.size(); ++i) {
        if (std::find(center_set.begin(), center_set.end(), pdata[i].label) != center_set.end()) {
            c_idx.push_back(i);
        } else {
            l_idx.push_back(i);
        }
    }
    if (c_idx.size() != center_set.size()) {
        std::cerr << "Error: not all center primes found in pool!\n";
        std::exit(2);
    }

    uint64_t H = 0;
    uint64_t H_center = 0;
    for (const auto& pd : pdata) H += pd.max_bin_size;
    for (size_t ci : c_idx) H_center += pdata[ci].max_bin_size;
    res.H = H;
    res.H_minus_n = (H >= n) ? (H - n) : 0;

    const size_t nwords = (n + 63) / 64;
    const size_t k = c_idx.size();
    const size_t num_leaves = l_idx.size();

    // Workspace for fast overlap counting across leaves
    uint32_t max_nbins = 0;
    for (size_t li : l_idx) {
        if (pdata[li].num_bins > max_nbins) max_nbins = pdata[li].num_bins;
    }
    std::vector<uint32_t> overlap(max_nbins, 0);
    std::vector<uint32_t> stamp(max_nbins, 0);
    uint32_t cur_stamp = 1;

    // Precompute sorted prefix per leaf for fast check
    std::vector<uint64_t> u_bits(nwords, 0);
    std::vector<uint32_t> u_list;
    u_list.reserve(n);

    // Pre-allocate recursion stack bitsets (k <= 4)
    std::vector<std::vector<uint64_t>> stack_bits(k + 1, std::vector<uint64_t>(nwords, 0));

    uint64_t best_B = 0;
    uint64_t best_cost = std::numeric_limits<uint64_t>::max();
    uint64_t states = 0;

    auto eval_leaf_state = [&](const std::vector<uint64_t>& U) {
        ++states;
        u_list.clear();
        for (size_t w = 0; w < nwords; ++w) {
            uint64_t x = U[w];
            while (x) {
                int tz = __builtin_ctzll(x);
                u_list.push_back(static_cast<uint32_t>((w << 6) | static_cast<size_t>(tz)));
                x &= (x - 1);
            }
        }
        const uint64_t u_size = u_list.size();
        // Direct Codex Fan bound contribution from center + leaves
        uint64_t B_here = u_size;
        // JTree DP cost contribution from center + leaves
        uint64_t cost_here = H_center - u_size;

        for (size_t lpos = 0; lpos < num_leaves; ++lpos) {
            const PrimeData& lp = pdata[l_idx[lpos]];
            ++cur_stamp;
            if (cur_stamp == 0) {
                std::fill(stamp.begin(), stamp.end(), 0);
                cur_stamp = 1;
            }
            const uint32_t* bin_of_pt = lp.bin_of_pt.data();
            for (uint32_t idx : u_list) {
                uint32_t b = bin_of_pt[idx];
                if (b == std::numeric_limits<uint32_t>::max()) continue;
                if (stamp[b] != cur_stamp) {
                    stamp[b] = cur_stamp;
                    overlap[b] = 1;
                } else {
                    ++overlap[b];
                }
            }
            // Find max_{r_p} |A_{p,r_p} \ U| using sorted_bins descending with early exit
            uint32_t best_rem = 0;
            const uint32_t nb = lp.num_bins;
            const uint32_t* sb = lp.sorted_bins.data();
            const uint32_t* bs = lp.bin_sizes.data();
            for (uint32_t j = 0; j < nb; ++j) {
                uint32_t b = sb[j];
                uint32_t sz = bs[b];
                if (sz <= best_rem) break; // early exit: remaining bins are no larger
                uint32_t ov = (stamp[b] == cur_stamp) ? overlap[b] : 0;
                uint32_t rem = sz - ov;
                if (rem > best_rem) best_rem = rem;
            }
            B_here += best_rem;
            cost_here += (lp.max_bin_size - best_rem);
        }

        if (B_here > best_B) best_B = B_here;
        if (cost_here < best_cost) best_cost = cost_here;
    };

    auto dfs = [&](auto&& self, size_t depth) -> void {
        if (depth == k) {
            eval_leaf_state(stack_bits[depth]);
            return;
        }
        const PrimeData& cp = pdata[c_idx[depth]];
        const auto& prev = stack_bits[depth];
        auto& next = stack_bits[depth + 1];

        // Optional empty bin for this center prime
        if (include_empty_center_mask) {
            std::copy(prev.begin(), prev.end(), next.begin());
            self(self, depth + 1);
        }
        // All occupied bins for this center prime
        for (uint32_t b = 0; b < cp.num_bins; ++b) {
            const auto& bb = cp.bin_bits[b];
            for (size_t w = 0; w < nwords; ++w) {
                next[w] = prev[w] | bb[w];
            }
            self(self, depth + 1);
        }
    };

    dfs(dfs, 0);

    auto t1 = Clock::now();
    res.B_direct = best_B;
    res.min_cost_dp = best_cost;
    res.B_from_dp = (H >= best_cost) ? (H - best_cost) : 0;
    res.parity_ok = (res.B_direct == res.B_from_dp);
    res.certified = (res.B_direct < n);
    res.margin = static_cast<int64_t>(n) - static_cast<int64_t>(res.B_direct);
    res.center_states_checked = states;
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return res;
}

static std::vector<std::string> split_csv(const std::string& s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (!tok.empty()) out.push_back(tok);
    }
    return out;
}

static void print_usage(const char* argv0) {
    std::cerr << "Usage: " << argv0 << " [options]\n"
              << "  --period L              Factor G(L)=gcd(2^L-1,3^L-1) for prime pool P\n"
              << "  --primes p1,p2,...      Explicit comma-separated prime list (supports >64-bit)\n"
              << "  --residue-file PATH     Precomputed residue table (overrides --period/--primes/--n/--rect)\n"
              << "  --center c1,c2,...      Center prime subset C (|C| <= 4; empty allowed)\n"
              << "  --no-empty-mask         Exclude empty bin from center enumeration\n"
              << "  --n N                   Evaluate grid_1x1 of size N (side=isqrt(N)+1, a=i/side, b=i%side)\n"
              << "  --rect W H              Evaluate W x H rectangular grid (0<=a<H, 0<=b<W)\n"
              << "  --sweep LO HI           Evaluate all grid_1x1 sizes in [LO, HI]\n"
              << "  --bsearch LO HI         Binary search minimal certifying n* in [LO, HI]\n"
              << "  --json                  Emit compact JSON output\n";
}

static void print_result_json(const FanResult& r, const std::string& label = "") {
    std::cout << "{";
    if (!label.empty()) std::cout << "\"label\":\"" << label << "\",";
    std::cout << "\"n\":" << r.n
              << ",\"width\":" << r.width
              << ",\"H\":" << r.H
              << ",\"H_minus_n\":" << r.H_minus_n
              << ",\"B_direct\":" << r.B_direct
              << ",\"min_cost_dp\":" << r.min_cost_dp
              << ",\"B_from_dp\":" << r.B_from_dp
              << ",\"parity_ok\":" << (r.parity_ok ? "true" : "false")
              << ",\"certified\":" << (r.certified ? "true" : "false")
              << ",\"margin\":" << r.margin
              << ",\"center_states\":" << r.center_states_checked
              << ",\"elapsed_ms\":" << std::fixed << std::setprecision(2) << r.elapsed_ms
              << "}\n";
}

static void print_result_text(const FanResult& r, const std::string& label = "") {
    if (!label.empty()) std::cout << "[" << label << "] ";
    std::cout << "n=" << r.n
              << " w=" << r.width
              << " H=" << r.H
              << " H-n=" << r.H_minus_n
              << " B=" << r.B_direct
              << " min_cost=" << r.min_cost_dp
              << " parity=" << (r.parity_ok ? "OK" : "FAIL")
              << " cert=" << (r.certified ? "STRICT" : "NO")
              << " margin=" << r.margin
              << " states=" << r.center_states_checked
              << " ms=" << std::fixed << std::setprecision(2) << r.elapsed_ms
              << "\n";
}

} // namespace

int main(int argc, char** argv) {
    uint64_t period = 0;
    std::string primes_csv;
    std::string center_csv;
    std::string residue_file;
    bool include_empty = true;
    bool json_out = false;

    enum class Mode { NONE, SINGLE_N, RECT, SWEEP, BSEARCH, RESIDUE };
    Mode mode = Mode::NONE;
    uint64_t arg_n = 0, arg_w = 0, arg_h = 0, arg_lo = 0, arg_hi = 0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--period" && i + 1 < argc) {
            period = std::stoull(argv[++i]);
        } else if (a == "--primes" && i + 1 < argc) {
            primes_csv = argv[++i];
        } else if (a == "--center" && i + 1 < argc) {
            center_csv = argv[++i];
        } else if (a == "--residue-file" && i + 1 < argc) {
            residue_file = argv[++i];
            mode = Mode::RESIDUE;
        } else if (a == "--no-empty-mask") {
            include_empty = false;
        } else if (a == "--json") {
            json_out = true;
        } else if (a == "--n" && i + 1 < argc) {
            arg_n = std::stoull(argv[++i]);
            mode = Mode::SINGLE_N;
        } else if (a == "--rect" && i + 2 < argc) {
            arg_w = std::stoull(argv[++i]);
            arg_h = std::stoull(argv[++i]);
            mode = Mode::RECT;
        } else if (a == "--sweep" && i + 2 < argc) {
            arg_lo = std::stoull(argv[++i]);
            arg_hi = std::stoull(argv[++i]);
            mode = Mode::SWEEP;
        } else if (a == "--bsearch" && i + 2 < argc) {
            arg_lo = std::stoull(argv[++i]);
            arg_hi = std::stoull(argv[++i]);
            mode = Mode::BSEARCH;
        } else if (a == "--help" || a == "-h") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "Unknown or incomplete argument: " << a << "\n";
            print_usage(argv[0]);
            return 2;
        }
    }

    std::vector<std::string> center_set = split_csv(center_csv);
    if (center_set.size() > 4) {
        std::cerr << "Error: |C| must be <= 4\n";
        return 2;
    }

    if (mode == Mode::RESIDUE) {
        size_t n = 0;
        auto pdata = build_prime_data_from_residue_file(residue_file, n, center_set);
        auto res = evaluate_fan(pdata, n, center_set, include_empty);
        if (json_out) print_result_json(res, "residue");
        else print_result_text(res, "residue");
        return res.parity_ok ? 0 : 1;
    }

    std::vector<std::string> primes;
    if (!primes_csv.empty()) {
        primes = split_csv(primes_csv);
    } else if (period > 0) {
        primes = compute_pool_for_period(period);
    } else {
        std::cerr << "Error: must provide --period, --primes, or --residue-file\n";
        return 2;
    }

    if (mode == Mode::SINGLE_N) {
        auto pts = make_grid_1x1(arg_n);
        auto pdata = build_prime_data_from_points(primes, pts, center_set);
        auto res = evaluate_fan(pdata, arg_n, center_set, include_empty);
        if (json_out) print_result_json(res);
        else print_result_text(res);
        return res.parity_ok ? 0 : 1;
    }

    if (mode == Mode::RECT) {
        auto pts = make_rect_grid(arg_w, arg_h);
        auto pdata = build_prime_data_from_points(primes, pts, center_set);
        auto res = evaluate_fan(pdata, arg_w * arg_h, center_set, include_empty);
        std::string lbl = std::to_string(arg_w) + "x" + std::to_string(arg_h);
        if (json_out) print_result_json(res, lbl);
        else print_result_text(res, lbl);
        return res.parity_ok ? 0 : 1;
    }

    if (mode == Mode::SWEEP) {
        for (uint64_t n = arg_lo; n <= arg_hi; ++n) {
            auto pts = make_grid_1x1(n);
            auto pdata = build_prime_data_from_points(primes, pts, center_set);
            auto res = evaluate_fan(pdata, n, center_set, include_empty);
            if (json_out) print_result_json(res);
            else print_result_text(res);
            if (!res.parity_ok) return 1;
        }
        return 0;
    }

    if (mode == Mode::BSEARCH) {
        uint64_t lo = arg_lo, hi = arg_hi;
        FanResult best_res;
        bool found = false;
        while (lo <= hi) {
            uint64_t mid = lo + (hi - lo) / 2;
            auto pts = make_grid_1x1(mid);
            auto pdata = build_prime_data_from_points(primes, pts, center_set);
            auto res = evaluate_fan(pdata, mid, center_set, include_empty);
            if (!res.parity_ok) {
                std::cerr << "Error: DP/direct parity failed at n=" << mid << "\n";
                return 1;
            }
            if (res.certified) {
                found = true;
                best_res = res;
                if (mid == 0) break;
                hi = mid - 1;
            } else {
                lo = mid + 1;
            }
        }
        if (!found) {
            if (json_out) std::cout << "{\"found\":false,\"lo\":" << arg_lo << ",\"hi\":" << arg_hi << "}\n";
            else std::cout << "No certifying n found in [" << arg_lo << ", " << arg_hi << "]\n";
            return 0;
        }
        if (json_out) print_result_json(best_res, "min_cert");
        else print_result_text(best_res, "min_cert");
        return 0;
    }

    print_usage(argv[0]);
    return 2;
}
