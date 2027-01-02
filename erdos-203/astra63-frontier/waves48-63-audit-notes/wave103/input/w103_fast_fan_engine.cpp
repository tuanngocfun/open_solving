// Wave 103 Exact Fan Upper-Bound Engine (C++17 + GMP).
// Zero warnings under: g++ -O3 -std=c++17 -Wall -Wextra -Werror ... -lgmp
//
// Exact direct Fan Bound:
//   B_direct = max_{r_C} (|U(r_C)| + sum_{p not in C} max_r |A_{p,r} \ U(r_C)|)
//   min_cost_dp = min_{r_C} (H - value(r_C)) = H - B_direct
//   B_from_dp   = H - min_cost_dp
//   margin      = n - B_direct
//
// Modes:
//   --primes p1,p2,... --center c1,c2,... --n N [--json]
//   --all
//       Reads one line per row from stdin:
//         L n width centers_csv H B_direct min_cost_dp B_from_dp margin prime_count p1:v1 p2:v2 ...
//       (centers_csv may be "NONE" when width == 0.)
//       Strictly binds EVERY declared metadata field against the independent
//       exact residue-fibre recomputation. Rejects ANY single-field metadata
//       spoof with non-zero exit code and a JSON error object on stdout.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <gmp.h>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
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
    Bitset size1_union;              // union of all size-1 buckets
};

static uint64_t isqrt_u64(uint64_t n) {
    uint64_t r = static_cast<uint64_t>(std::sqrt(static_cast<long double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

static bool parse_strict_i64(const std::string& s, long long& out) {
    if (s.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (s[0] == '-') {
        neg = true;
        i = 1;
    }
    if (i >= s.size()) return false;
    for (; i < s.size(); ++i) {
        if (s[i] < '0' || s[i] > '9') return false;
    }
    try {
        size_t pos = 0;
        long long val = std::stoll(s, &pos, 10);
        if (pos != s.size()) return false;
        (void)neg;
        out = val;
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

static bool parse_positive_u64_str(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        if (c < '0' || c > '9') return false;
    }
    if (s == "0") return false;
    return true;
}

static std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 4);
    for (char c : s) {
        if (c == '"' || c == '\\') {
            out.push_back('\\');
            out.push_back(c);
        } else if (c == '\n') {
            out += "\\n";
        } else if (c == '\r') {
            out += "\\r";
        } else if (c == '\t') {
            out += "\\t";
        } else {
            out.push_back(c);
        }
    }
    return out;
}

static void emit_json_error(const std::string& code, const std::string& message,
                            const std::string& L_str = "") {
    std::cout << "{\"ok\":false,\"code\":\"" << json_escape(code)
              << "\",\"message\":\"" << json_escape(message) << "\"";
    if (!L_str.empty()) {
        std::cout << ",\"L\":\"" << json_escape(L_str) << "\"";
    }
    std::cout << "}\n";
}

static std::vector<std::string> split_csv_strict(const std::string& s) {
    if (s == "NONE" || s.empty()) return {};
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        out.push_back(tok);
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
        for (int a = 1; a <= max_a; ++a) {
            p2[static_cast<size_t>(a)] = (p2[static_cast<size_t>(a - 1)] * 2ULL) % pu;
        }
        std::vector<uint64_t> p3(static_cast<size_t>(max_b + 1), 1ULL);
        for (int b = 1; b <= max_b; ++b) {
            p3[static_cast<size_t>(b)] = (p3[static_cast<size_t>(b - 1)] * 3ULL) % pu;
        }

        std::unordered_map<uint64_t, size_t> bucket_idx;
        bucket_idx.reserve(pts.size() * 2);
        std::vector<Bitset> masks;
        for (size_t i = 0; i < pts.size(); ++i) {
            uint64_t key = static_cast<uint64_t>(
                (static_cast<unsigned __int128>(p2[static_cast<size_t>(pts[i].first)]) *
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
    int prime_count = 0;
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
    if (n <= 0) {
        throw std::runtime_error("Invalid n <= 0");
    }
    if (primes.empty()) {
        throw std::runtime_error("Empty prime pool");
    }
    std::unordered_set<std::string> prime_set;
    for (const auto& ps : primes) {
        if (!prime_set.insert(ps).second) {
            throw std::runtime_error("Duplicate prime in pool: " + ps);
        }
    }
    std::unordered_map<std::string, size_t> center_pos;
    for (size_t i = 0; i < centers.size(); ++i) {
        if (prime_set.find(centers[i]) == prime_set.end()) {
            throw std::runtime_error("Center prime not in pool: " + centers[i]);
        }
        if (!center_pos.emplace(centers[i], i).second) {
            throw std::runtime_error("Duplicate center prime: " + centers[i]);
        }
    }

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

    std::vector<std::vector<Bitset>> center_masks(centers.size());
    std::vector<LeafPrime> leaf_primes;
    int all_size1_leaf_count = 0;
    int H = 0;

    for (const std::string& ps : primes) {
        auto masks = build_prime_masks(ps, pts, max_a, max_b, nw);
        int partition_sum = 0;
        int max_sz = 0;
        for (const auto& m : masks) {
            partition_sum += m.cnt;
            if (m.cnt > max_sz) max_sz = m.cnt;
        }
        if (partition_sum != n) {
            throw std::runtime_error("Residue fibres do not partition grid for p=" + ps);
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

    int B_direct = -1;
    int min_cost = std::numeric_limits<int>::max();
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
    fr.prime_count = static_cast<int>(primes.size());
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

static void print_fan_result_json(const FanResult& fr, const std::string& L_str = "") {
    std::cout << "{";
    if (!L_str.empty()) {
        std::cout << "\"L\":" << L_str << ",";
    }
    std::cout << "\"n\":" << fr.n
              << ",\"width\":" << fr.width
              << ",\"prime_count\":" << fr.prime_count
              << ",\"H\":" << fr.H
              << ",\"H_minus_n\":" << (fr.H - fr.n)
              << ",\"B_direct\":" << fr.B_direct
              << ",\"min_cost_dp\":" << fr.min_cost_dp
              << ",\"B_from_dp\":" << fr.B_from_dp
              << ",\"parity_ok\":" << (fr.parity_ok ? "true" : "false")
              << ",\"certified\":" << (fr.certified ? "true" : "false")
              << ",\"margin\":" << fr.margin
              << ",\"center_states\":" << fr.center_states
              << "}";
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
            emit_json_error("W103_FAN_ERR_UNKNOWN_ARG", "Unknown arg: " + arg);
            return 2;
        }
    }

    if (all_mode) {
        // Strict line format:
        //   L n width centers_csv H B_direct min_cost_dp B_from_dp margin prime_count p1:v1 p2:v2 ...
        std::string line;
        std::vector<std::pair<std::string, FanResult>> results;
        std::unordered_set<std::string> seen_L;
        while (std::getline(std::cin, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string L_str, n_s, width_s, centers_csv_s, H_s, B_direct_s,
                        min_cost_s, B_from_dp_s, margin_s, prime_count_s;
            if (!(iss >> L_str >> n_s >> width_s >> centers_csv_s >> H_s >> B_direct_s
                      >> min_cost_s >> B_from_dp_s >> margin_s >> prime_count_s)) {
                emit_json_error("W103_FAN_ERR_MALFORMED_LINE",
                                "Expected: L n width centers_csv H B_direct min_cost_dp B_from_dp margin prime_count p1:v1 ...");
                return 2;
            }
            if (!parse_positive_u64_str(L_str)) {
                emit_json_error("W103_FAN_ERR_INVALID_L", "Invalid period L: " + L_str, L_str);
                return 1;
            }
            if (!seen_L.insert(L_str).second) {
                emit_json_error("W103_FAN_ERR_DUPLICATE_PERIOD", "Duplicate period L=" + L_str, L_str);
                return 1;
            }
            long long row_n = 0, decl_width = 0, decl_H = 0, decl_B_direct = 0;
            long long decl_min_cost = 0, decl_B_from_dp = 0, decl_margin = 0, decl_prime_count = 0;
            if (!parse_strict_i64(n_s, row_n) ||
                !parse_strict_i64(width_s, decl_width) ||
                !parse_strict_i64(H_s, decl_H) ||
                !parse_strict_i64(B_direct_s, decl_B_direct) ||
                !parse_strict_i64(min_cost_s, decl_min_cost) ||
                !parse_strict_i64(B_from_dp_s, decl_B_from_dp) ||
                !parse_strict_i64(margin_s, decl_margin) ||
                !parse_strict_i64(prime_count_s, decl_prime_count)) {
                emit_json_error("W103_FAN_ERR_TYPE_PARSE", "Non-integer metadata field for L=" + L_str, L_str);
                return 1;
            }

            std::vector<std::string> primes;
            std::unordered_set<std::string> seen_p;
            std::string tok;
            while (iss >> tok) {
                size_t col = tok.find(':');
                if (col == std::string::npos || col == 0 || col + 1 >= tok.size()) {
                    emit_json_error("W103_FAN_ERR_FACTOR_FORMAT", "Invalid p:v token: " + tok, L_str);
                    return 1;
                }
                std::string ps = tok.substr(0, col);
                std::string vs = tok.substr(col + 1);
                if (!parse_positive_u64_str(ps) || !parse_positive_u64_str(vs)) {
                    emit_json_error("W103_FAN_ERR_FACTOR_VALUE", "Invalid p:v numeric values: " + tok, L_str);
                    return 1;
                }
                if (!seen_p.insert(ps).second) {
                    emit_json_error("W103_FAN_ERR_DUPLICATE_PRIME", "Duplicate prime p=" + ps, L_str);
                    return 1;
                }
                primes.push_back(std::move(ps));
            }

            if (static_cast<long long>(primes.size()) != decl_prime_count) {
                emit_json_error(
                    "W103_FAN_ERR_PRIME_COUNT_MISMATCH",
                    "Declared prime_count=" + std::to_string(decl_prime_count) +
                        " != actual " + std::to_string(primes.size()),
                    L_str);
                return 1;
            }

            std::vector<std::string> centers = split_csv_strict(centers_csv_s);
            if (centers_csv_s != "NONE") {
                for (const auto& cs : centers) {
                    if (!parse_positive_u64_str(cs)) {
                        emit_json_error("W103_FAN_ERR_INVALID_CENTER", "Invalid center value: " + cs, L_str);
                        return 1;
                    }
                }
            }
            if (static_cast<long long>(centers.size()) != decl_width) {
                emit_json_error(
                    "W103_FAN_ERR_WIDTH_MISMATCH",
                    "Declared width=" + std::to_string(decl_width) +
                        " != centers length " + std::to_string(centers.size()),
                    L_str);
                return 1;
            }

            FanResult fr;
            try {
                fr = evaluate_fan(primes, centers, static_cast<int>(row_n));
            } catch (const std::exception& exc) {
                emit_json_error("W103_FAN_ERR_EVAL_FAILED", exc.what(), L_str);
                return 1;
            }

            // Strictly bind EVERY metadata field.
            if (fr.width != decl_width) {
                emit_json_error("W103_FAN_ERR_WIDTH_MISMATCH",
                                "Recomputed width=" + std::to_string(fr.width) +
                                    " != declared " + std::to_string(decl_width),
                                L_str);
                return 1;
            }
            if (fr.H != decl_H) {
                emit_json_error("W103_FAN_ERR_H_MISMATCH",
                                "Recomputed H=" + std::to_string(fr.H) +
                                    " != declared " + std::to_string(decl_H),
                                L_str);
                return 1;
            }
            if (fr.B_direct != decl_B_direct) {
                emit_json_error("W103_FAN_ERR_B_DIRECT_MISMATCH",
                                "Recomputed B_direct=" + std::to_string(fr.B_direct) +
                                    " != declared " + std::to_string(decl_B_direct),
                                L_str);
                return 1;
            }
            if (fr.min_cost_dp != decl_min_cost) {
                emit_json_error("W103_FAN_ERR_MIN_COST_DP_MISMATCH",
                                "Recomputed min_cost_dp=" + std::to_string(fr.min_cost_dp) +
                                    " != declared " + std::to_string(decl_min_cost),
                                L_str);
                return 1;
            }
            if (fr.B_from_dp != decl_B_from_dp) {
                emit_json_error("W103_FAN_ERR_B_FROM_DP_MISMATCH",
                                "Recomputed B_from_dp=" + std::to_string(fr.B_from_dp) +
                                    " != declared " + std::to_string(decl_B_from_dp),
                                L_str);
                return 1;
            }
            if (fr.margin != decl_margin) {
                emit_json_error("W103_FAN_ERR_MARGIN_MISMATCH",
                                "Recomputed margin=" + std::to_string(fr.margin) +
                                    " != declared " + std::to_string(decl_margin),
                                L_str);
                return 1;
            }
            if (!fr.parity_ok) {
                emit_json_error("W103_FAN_ERR_PARITY_MISMATCH",
                                "B_direct != B_from_dp for L=" + L_str, L_str);
                return 1;
            }
            if (!fr.certified) {
                emit_json_error("W103_FAN_ERR_NOT_STRICT",
                                "Recomputed B_direct=" + std::to_string(fr.B_direct) +
                                    " is not strictly < n=" + std::to_string(fr.n),
                                L_str);
                return 1;
            }
            results.emplace_back(L_str, fr);
        }

        std::cout << "{\"ok\":true,\"checked\":" << results.size() << ",\"rows\":[";
        for (size_t i = 0; i < results.size(); ++i) {
            if (i > 0) std::cout << ",";
            print_fan_result_json(results[i].second, results[i].first);
        }
        std::cout << "]}\n";
        return 0;
    }

    if (primes_csv.empty() || n <= 0) {
        emit_json_error("W103_FAN_ERR_USAGE",
                        "Usage: --primes p1,p2,... --center c1,c2,...|NONE --n N [--json] | --all");
        return 2;
    }
    try {
        FanResult fr = evaluate_fan(split_csv_strict(primes_csv), split_csv_strict(center_csv), n);
        print_fan_result_json(fr);
        std::cout << "\n";
        return 0;
    } catch (const std::exception& exc) {
        emit_json_error("W103_FAN_ERR_EVAL_FAILED", exc.what());
        return 1;
    }
}
