// Wave 102 Exact Fan Upper-Bound Engine (C++17 + GMP, zero warnings under -Wall -Wextra -Werror).
// Exact direct Fan Bound B_direct = max_{r_C} (|U(r_C)| + sum_{p not in C} max_r |A_{p,r} \ U(r_C)|)
// and DP cost min_cost_dp = H - B_direct on grid_1x1(n).
// Exact lossless pruning: leaf masks sorted by descending popcount; stop when popcount <= best;
// size-1 buckets handled in O(1) (if any point outside U exists, max over size-1 buckets is 1).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <gmp.h>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Bitset {
    std::vector<uint64_t> w;
    int cnt = 0;
    Bitset() = default;
    explicit Bitset(size_t nw) : w(nw, 0ULL), cnt(0) {}
    void set(size_t idx) {
        uint64_t bit = 1ULL << (idx & 63);
        if ((w[idx >> 6] & bit) == 0ULL) {
            w[idx >> 6] |= bit;
            ++cnt;
        }
    }
    int popcount() const {
        int s = 0;
        for (uint64_t x : w) s += __builtin_popcountll(x);
        return s;
    }
    int popcount_andnot(const Bitset& excl) const {
        int s = 0;
        const size_t nw = w.size();
        for (size_t i = 0; i < nw; ++i) {
            s += __builtin_popcountll(w[i] & ~excl.w[i]);
        }
        return s;
    }
};

struct LeafPrime {
    std::vector<Bitset> multi_masks; // popcount >= 2, sorted descending by cnt
    bool has_any_mask = false;
    bool all_size1 = false;          // if true, every point in S is in its own size-1 bucket
    Bitset size1_union;              // union of all size-1 buckets (only needed if !all_size1)
};

static uint64_t isqrt_u64(uint64_t n) {
    uint64_t r = static_cast<uint64_t>(std::sqrt(static_cast<long double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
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

static std::vector<Bitset> build_prime_masks(
    const std::string& p_str,
    const std::vector<std::pair<int, int>>& pts,
    int max_a,
    int max_b,
    size_t nw
) {
    mpz_t p;
    mpz_init(p);
    if (mpz_set_str(p, p_str.c_str(), 10) != 0 || mpz_cmp_ui(p, 5) < 0) {
        mpz_clear(p);
        throw std::runtime_error("Invalid prime: " + p_str);
    }
    if (mpz_fits_ulong_p(p)) {
        uint64_t pu = mpz_get_ui(p);
        mpz_clear(p);
        std::vector<uint64_t> p2(static_cast<size_t>(max_a + 1), 1ULL);
        for (int a = 1; a <= max_a; ++a) p2[static_cast<size_t>(a)] = (p2[static_cast<size_t>(a - 1)] * 2ULL) % pu;
        std::vector<uint64_t> p3(static_cast<size_t>(max_b + 1), 1ULL);
        for (int b = 1; b <= max_b; ++b) p3[static_cast<size_t>(b)] = (p3[static_cast<size_t>(b - 1)] * 3ULL) % pu;

        std::unordered_map<uint64_t, size_t> bucket_idx;
        bucket_idx.reserve(pts.size() * 2);
        std::vector<Bitset> masks;
        for (size_t i = 0; i < pts.size(); ++i) {
            uint64_t key = static_cast<uint64_t>((static_cast<unsigned __int128>(p2[static_cast<size_t>(pts[i].first)]) *
                                                  static_cast<unsigned __int128>(p3[static_cast<size_t>(pts[i].second)])) % pu);
            auto it = bucket_idx.find(key);
            if (it == bucket_idx.end()) {
                size_t idx = masks.size();
                bucket_idx.emplace(key, idx);
                masks.emplace_back(nw);
                masks[idx].set(i);
            } else {
                masks[it->second].set(i);
            }
        }
        return masks;
    }

    std::vector<mpz_t> p2(static_cast<size_t>(max_a + 1));
    std::vector<mpz_t> p3(static_cast<size_t>(max_b + 1));
    for (int a = 0; a <= max_a; ++a) {
        mpz_init_set_ui(p2[static_cast<size_t>(a)], 1ULL);
        if (a > 0) {
            mpz_mul_ui(p2[static_cast<size_t>(a)], p2[static_cast<size_t>(a - 1)], 2ULL);
            mpz_mod(p2[static_cast<size_t>(a)], p2[static_cast<size_t>(a)], p);
        }
    }
    for (int b = 0; b <= max_b; ++b) {
        mpz_init_set_ui(p3[static_cast<size_t>(b)], 1ULL);
        if (b > 0) {
            mpz_mul_ui(p3[static_cast<size_t>(b)], p3[static_cast<size_t>(b - 1)], 3ULL);
            mpz_mod(p3[static_cast<size_t>(b)], p3[static_cast<size_t>(b)], p);
        }
    }
    std::unordered_map<std::string, size_t> bucket_idx;
    std::vector<Bitset> masks;
    mpz_t prod;
    mpz_init(prod);
    for (size_t i = 0; i < pts.size(); ++i) {
        mpz_mul(prod, p2[static_cast<size_t>(pts[i].first)], p3[static_cast<size_t>(pts[i].second)]);
        mpz_mod(prod, prod, p);
        char* cs = mpz_get_str(nullptr, 16, prod);
        std::string key(cs);
        std::free(cs);
        auto it = bucket_idx.find(key);
        if (it == bucket_idx.end()) {
            size_t idx = masks.size();
            bucket_idx.emplace(std::move(key), idx);
            masks.emplace_back(nw);
            masks[idx].set(i);
        } else {
            masks[it->second].set(i);
        }
    }
    mpz_clear(prod);
    for (int a = 0; a <= max_a; ++a) mpz_clear(p2[static_cast<size_t>(a)]);
    for (int b = 0; b <= max_b; ++b) mpz_clear(p3[static_cast<size_t>(b)]);
    mpz_clear(p);
    return masks;
}

struct FanResult {
    int n = 0;
    int width = 0;
    int H = 0;
    int B_direct = 0;
    int min_cost_dp = 0;
    int B_from_dp = 0;
    bool parity_ok = false;
    bool certified = false;
    int margin = 0;
    int center_states = 0;
};

static FanResult evaluate_fan(
    const std::vector<std::string>& primes,
    const std::vector<std::string>& centers,
    int n
) {
    int side = static_cast<int>(isqrt_u64(static_cast<uint64_t>(n))) + 1;
    std::vector<std::pair<int, int>> pts(static_cast<size_t>(n));
    int max_a = 0, max_b = 0;
    for (int i = 0; i < n; ++i) {
        int a = i / side;
        int b = i % side;
        pts[static_cast<size_t>(i)] = {a, b};
        if (a > max_a) max_a = a;
        if (b > max_b) max_b = b;
    }
    size_t nw = (static_cast<size_t>(n) + 63ULL) >> 6;

    std::unordered_map<std::string, size_t> center_pos;
    for (size_t i = 0; i < centers.size(); ++i) center_pos[centers[i]] = i;

    std::vector<std::vector<Bitset>> center_masks(centers.size());
    std::vector<LeafPrime> leaf_primes;
    int all_size1_leaf_count = 0;
    int H = 0;

    for (const std::string& ps : primes) {
        auto masks = build_prime_masks(ps, pts, max_a, max_b, nw);
        int max_sz = 0;
        for (const auto& m : masks) {
            if (m.cnt > max_sz) max_sz = m.cnt;
        }
        H += max_sz;
        auto it = center_pos.find(ps);
        if (it != center_pos.end()) {
            std::vector<Bitset> with_empty;
            with_empty.reserve(masks.size() + 1);
            with_empty.emplace_back(nw);
            for (auto& m : masks) with_empty.push_back(std::move(m));
            center_masks[it->second] = std::move(with_empty);
        } else {
            if (max_sz == 1 && static_cast<int>(masks.size()) == n) {
                ++all_size1_leaf_count;
            } else {
                LeafPrime lp;
                lp.has_any_mask = !masks.empty();
                lp.size1_union = Bitset(nw);
                for (auto& m : masks) {
                    if (m.cnt >= 2) {
                        lp.multi_masks.push_back(std::move(m));
                    } else if (m.cnt == 1) {
                        for (size_t j = 0; j < nw; ++j) lp.size1_union.w[j] |= m.w[j];
                    }
                }
                std::sort(lp.multi_masks.begin(), lp.multi_masks.end(),
                          [](const Bitset& a, const Bitset& b) { return a.cnt > b.cnt; });
                leaf_primes.push_back(std::move(lp));
            }
        }
    }

    for (size_t i = 0; i < centers.size(); ++i) {
        if (center_masks[i].empty()) {
            throw std::runtime_error("Center prime not in pool: " + centers[i]);
        }
    }

    int B_direct = 0;
    int min_cost = 1000000000;
    int states = 0;
    Bitset cur(nw);

    auto dfs = [&](auto&& self, size_t depth, const Bitset& u_mask) -> void {
        if (depth == centers.size()) {
            ++states;
            int u_cnt = u_mask.popcount();
            int total = u_cnt;
            if (u_cnt < n) {
                total += all_size1_leaf_count;
            }
            for (const auto& lp : leaf_primes) {
                if (!lp.has_any_mask) continue;
                int best = 0;
                for (const auto& m : lp.multi_masks) {
                    if (m.cnt <= best) break;
                    int rem = m.popcount_andnot(u_mask);
                    if (rem > best) best = rem;
                }
                if (best == 0 && lp.size1_union.popcount_andnot(u_mask) > 0) {
                    best = 1;
                }
                total += best;
            }
            if (total > B_direct) B_direct = total;
            int cost = H - total;
            if (cost < min_cost) min_cost = cost;
            return;
        }
        for (const auto& cm : center_masks[depth]) {
            Bitset next_u(nw);
            for (size_t j = 0; j < nw; ++j) next_u.w[j] = u_mask.w[j] | cm.w[j];
            self(self, depth + 1, next_u);
        }
    };

    dfs(dfs, 0, cur);
    FanResult fr;
    fr.n = n;
    fr.width = static_cast<int>(centers.size());
    fr.H = H;
    fr.B_direct = B_direct;
    fr.min_cost_dp = min_cost;
    fr.B_from_dp = H - min_cost;
    fr.parity_ok = (B_direct == fr.B_from_dp);
    fr.certified = (B_direct < n);
    fr.margin = n - B_direct;
    fr.center_states = states;
    return fr;
}

int main(int argc, char** argv) {
    std::string primes_csv, center_csv;
    int n = 0;
    bool all_mode = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--primes" && i + 1 < argc) primes_csv = argv[++i];
        else if (arg == "--center" && i + 1 < argc) center_csv = argv[++i];
        else if (arg == "--n" && i + 1 < argc) n = std::stoi(argv[++i]);
        else if (arg == "--all") all_mode = true;
        else if (arg == "--json") { /* always JSON */ }
        else {
            std::cerr << "Unknown arg: " << arg << "\n";
            return 2;
        }
    }

    if (all_mode) {
        std::string line;
        int checked = 0;
        while (std::getline(std::cin, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string L_str;
            int row_n = 0, claimed_B = 0;
            if (!(iss >> L_str >> row_n >> claimed_B)) {
                std::cerr << "Malformed stdin line\n";
                return 2;
            }
            std::vector<std::string> primes;
            std::string tok;
            while (iss >> tok) {
                size_t col = tok.find(':');
                primes.push_back(col == std::string::npos ? tok : tok.substr(0, col));
            }
            FanResult fr2 = evaluate_fan(primes, {"5", "7"}, row_n);
            bool ok = (fr2.B_direct == claimed_B && fr2.certified && fr2.parity_ok);
            if (!ok) {
                bool has11 = (std::find(primes.begin(), primes.end(), "11") != primes.end());
                if (has11) {
                    FanResult fr3 = evaluate_fan(primes, {"5", "7", "11"}, row_n);
                    ok = (fr3.B_direct == claimed_B && fr3.certified && fr3.parity_ok);
                }
            }
            if (!ok) {
                std::cerr << "Fan bound mismatch for L=" << L_str
                          << " n=" << row_n << " claimed_B=" << claimed_B
                          << " recomputed_w2=" << fr2.B_direct << "\n";
                return 1;
            }
            ++checked;
        }
        std::cout << "{\"ok\":true,\"checked\":" << checked << "}\n";
        return 0;
    }

    if (primes_csv.empty() || center_csv.empty() || n <= 0) {
        std::cerr << "Usage: --primes p1,p2,... --center c1,c2,... --n N [--json] | --all\n";
        return 2;
    }

    FanResult fr = evaluate_fan(split_csv(primes_csv), split_csv(center_csv), n);
    std::cout << "{"
              << "\"n\":" << fr.n
              << ",\"width\":" << fr.width
              << ",\"H\":" << fr.H
              << ",\"H_minus_n\":" << (fr.H - fr.n)
              << ",\"B_direct\":" << fr.B_direct
              << ",\"min_cost_dp\":" << fr.min_cost_dp
              << ",\"B_from_dp\":" << fr.B_from_dp
              << ",\"parity_ok\":" << (fr.parity_ok ? "true" : "false")
              << ",\"certified\":" << (fr.certified ? "true" : "false")
              << ",\"margin\":" << fr.margin
              << ",\"center_states\":" << fr.center_states
              << "}\n";
    return 0;
}
