// w104_per_center_topk_engine.cpp
// Wave 104 Per-Center Top-K Residual Engine (C++17 + GMP)
// Computes exact universal top-K residual fan bounds:
//   B_C^{topK}(P_L, Q_cand, K, S) =
//     max_{r_C} ( |U(r_C)| + sum_{p in P_L \ C} w_p(S \ U(r_C))
//                 + (|S \ U| > 0 ? K + sum_{top-K of q in Q_cand} max(0, w_q(S \ U) - 1) : 0) )
// where if K > |Q_cand|, extra primes contribute +1 singleton each (when S \ U nonempty).
// Uses GMP (mpz_probab_prime_p, exact mpz modular verification) for prime validation.

#include <gmp.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) {
    return static_cast<uint64_t>((static_cast<__uint128_t>(a) * b) % m);
}

inline uint64_t powmod64(uint64_t base, uint64_t exp, uint64_t m) {
    uint64_t res = 1 % m;
    base %= m;
    while (exp > 0) {
        if (exp & 1) res = mulmod64(res, base, m);
        base = mulmod64(base, base, m);
        exp >>= 1;
    }
    return res;
}

bool is_prime_gmp(uint64_t p) {
    if (p < 2) return false;
    mpz_t z;
    mpz_init(z);
    mpz_set_ui(z, static_cast<unsigned long>(p));
    int r = mpz_probab_prime_p(z, 50);
    mpz_clear(z);
    return r >= 1;
}

// Representation of non-singleton fibres (size >= 2) for a prime p on grid S.
struct PrimeFibres {
    uint64_t p = 0;
    int max_w = 1;                 // whole-grid w_p(S)
    std::vector<int> fibre_offs;   // size = num_fibres + 1
    std::vector<int> fibre_pts;    // flattened point indices, sorted by fibre size desc
};

// Build non-singleton fibres for prime p on grid {0..I-1} x {0..J-1}
PrimeFibres build_prime_fibres(uint64_t p, int I, int J,
                               const std::vector<uint64_t>& pow2_tbl_unused = {}) {
    (void)pow2_tbl_unused;
    const int n = I * J;
    std::vector<uint64_t> p2(I), p3(J);
    p2[0] = 1 % p;
    for (int i = 1; i < I; ++i) p2[i] = mulmod64(p2[i - 1], 2, p);
    p3[0] = 1 % p;
    for (int j = 1; j < J; ++j) p3[j] = mulmod64(p3[j - 1], 3, p);

    std::vector<std::pair<uint64_t, int>> entries;
    entries.reserve(n);
    for (int i = 0; i < I; ++i) {
        uint64_t a = p2[i];
        int base = i * J;
        for (int j = 0; j < J; ++j) {
            entries.emplace_back(mulmod64(a, p3[j], p), base + j);
        }
    }
    std::sort(entries.begin(), entries.end());

    std::vector<std::vector<int>> ns_fibres;
    int max_w = 1;
    int idx = 0;
    while (idx < n) {
        int end = idx + 1;
        while (end < n && entries[end].first == entries[idx].first) ++end;
        int sz = end - idx;
        if (sz >= 2) {
            if (sz > max_w) max_w = sz;
            std::vector<int> f;
            f.reserve(sz);
            for (int k = idx; k < end; ++k) f.push_back(entries[k].second);
            ns_fibres.push_back(std::move(f));
        }
        idx = end;
    }

    // Sort non-singleton fibres descending by size for fast early exit.
    std::sort(ns_fibres.begin(), ns_fibres.end(),
              [](const std::vector<int>& a, const std::vector<int>& b) {
                  return a.size() > b.size();
              });

    PrimeFibres pf;
    pf.p = p;
    pf.max_w = max_w;
    pf.fibre_offs.reserve(ns_fibres.size() + 1);
    pf.fibre_offs.push_back(0);
    for (const auto& f : ns_fibres) {
        pf.fibre_pts.insert(pf.fibre_pts.end(), f.begin(), f.end());
        pf.fibre_offs.push_back(static_cast<int>(pf.fibre_pts.size()));
    }
    return pf;
}

// Compute w_p(S \ U) given outside[pt] == 1 iff pt in S \ U, and T_size = |S \ U|.
inline int residual_weight(const PrimeFibres& pf, const uint8_t* outside, int T_size) {
    if (T_size == 0) return 0;
    if (pf.max_w == 1) return 1;
    const int nf = static_cast<int>(pf.fibre_offs.size()) - 1;
    int best = 1;
    for (int f = 0; f < nf; ++f) {
        int start = pf.fibre_offs[f];
        int end = pf.fibre_offs[f + 1];
        int orig_sz = end - start;
        if (orig_sz <= best) break; // early exit: remaining fibres cannot beat best
        int cnt = 0;
        for (int k = start; k < end; ++k) {
            cnt += outside[pf.fibre_pts[k]];
        }
        if (cnt > best) best = cnt;
    }
    return best;
}

// Build full residue-to-points map for a core prime c.
struct CorePrime {
    uint64_t p = 0;
    // Allowed residue values: 1..p-1 (nonempty), plus optionally 0 (empty fibre).
    std::vector<int> allowed_r;
    // points_by_r[r] = list of point indices with 2^i * 3^j == r (mod p)
    std::vector<std::vector<int>> points_by_r;
};

CorePrime build_core_prime(uint64_t p, int I, int J, bool allow_empty) {
    CorePrime cp;
    cp.p = p;
    cp.points_by_r.resize(static_cast<size_t>(p));
    std::vector<uint64_t> p2(I), p3(J);
    p2[0] = 1 % p;
    for (int i = 1; i < I; ++i) p2[i] = mulmod64(p2[i - 1], 2, p);
    p3[0] = 1 % p;
    for (int j = 1; j < J; ++j) p3[j] = mulmod64(p3[j - 1], 3, p);
    for (int i = 0; i < I; ++i) {
        int base = i * J;
        for (int j = 0; j < J; ++j) {
            uint64_t r = mulmod64(p2[i], p3[j], p);
            cp.points_by_r[static_cast<size_t>(r)].push_back(base + j);
        }
    }
    if (allow_empty) cp.allowed_r.push_back(0);
    for (uint64_t r = 1; r < p; ++r) {
        if (!cp.points_by_r[static_cast<size_t>(r)].empty()) {
            cp.allowed_r.push_back(static_cast<int>(r));
        }
    }
    return cp;
}

// Compute outside[] and U_size for a given core assignment.
void build_center_state(int n, const std::vector<CorePrime>& core,
                        const std::vector<int>& r_idx,
                        std::vector<uint8_t>& outside, int& U_size) {
    (void)n;
    std::fill(outside.begin(), outside.end(), 1);
    U_size = 0;
    for (size_t c = 0; c < core.size(); ++c) {
        int r = r_idx[c];
        if (r == 0) continue;
        for (int pt : core[c].points_by_r[static_cast<size_t>(r)]) {
            if (outside[pt]) {
                outside[pt] = 0;
                ++U_size;
            }
        }
    }
}

void print_int_vec_json(const std::vector<int>& v) {
    std::cout << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) std::cout << ",";
        std::cout << v[i];
    }
    std::cout << "]";
}

std::vector<uint64_t> sieve_primes(uint64_t lo_excl, uint64_t hi_incl) {
    if (hi_incl < 2 || hi_incl <= lo_excl) return {};
    std::vector<uint8_t> is_p(static_cast<size_t>(hi_incl) + 1, 1);
    is_p[0] = 0;
    is_p[1] = 0;
    for (uint64_t i = 2; i * i <= hi_incl; ++i) {
        if (is_p[static_cast<size_t>(i)]) {
            for (uint64_t j = i * i; j <= hi_incl; j += i) {
                is_p[static_cast<size_t>(j)] = 0;
            }
        }
    }
    std::vector<uint64_t> out;
    for (uint64_t p = lo_excl + 1; p <= hi_incl; ++p) {
        if (is_p[static_cast<size_t>(p)]) out.push_back(p);
    }
    return out;
}

struct TaskConfig {
    int I = 40;
    int J = 50;
    bool allow_empty_core = false;
    std::vector<uint64_t> base_pool;
    std::vector<uint64_t> core_primes;
    std::vector<uint64_t> cand_pool;
    std::string mode = "sweep_topk";
    int k_min = 0;
    int k_max = 0;
    std::vector<int> fixed_center_r;
    std::vector<uint64_t> fixed_q;
    uint64_t sieve_q_min = 0;
    uint64_t sieve_q_max = 0;
    bool emit_top_q = false;
};

int run_task(const TaskConfig& cfg) {
    const int I = cfg.I;
    const int J = cfg.J;
    const int n = I * J;

    if (cfg.mode == "filter_heavy") {
        auto primes = sieve_primes(cfg.sieve_q_min, cfg.sieve_q_max);
        std::vector<uint64_t> base_sorted = cfg.base_pool;
        std::sort(base_sorted.begin(), base_sorted.end());
        std::vector<std::pair<int, uint64_t>> heavy;
        uint64_t total_cands = 0;
        for (uint64_t p : primes) {
            if (p <= 3) continue;
            if (std::binary_search(base_sorted.begin(), base_sorted.end(), p)) continue;
            ++total_cands;
            PrimeFibres pf = build_prime_fibres(p, I, J);
            if (pf.max_w > 1) {
                heavy.emplace_back(-pf.max_w, p);
            }
        }
        std::sort(heavy.begin(), heavy.end());
        std::cout << "{\"mode\":\"filter_heavy\",\"I\":" << I << ",\"J\":" << J
                  << ",\"q_min\":" << cfg.sieve_q_min << ",\"q_max\":" << cfg.sieve_q_max
                  << ",\"total_candidates\":" << total_cands
                  << ",\"heavy_count\":" << heavy.size()
                  << ",\"primes\":[";
        for (size_t i = 0; i < heavy.size(); ++i) {
            if (i) std::cout << ",";
            std::cout << heavy[i].second;
        }
        std::cout << "],\"weights\":[";
        for (size_t i = 0; i < heavy.size(); ++i) {
            if (i) std::cout << ",";
            std::cout << (-heavy[i].first);
        }
        std::cout << "]}\n";
        return 0;
    }

    // Validate base pool and core primes with GMP.
    std::vector<uint64_t> base_sorted = cfg.base_pool;
    std::sort(base_sorted.begin(), base_sorted.end());
    for (size_t i = 0; i < base_sorted.size(); ++i) {
        if (base_sorted[i] <= 3 || !is_prime_gmp(base_sorted[i])) {
            std::cerr << "ERROR: invalid base pool prime " << base_sorted[i] << "\n";
            return 2;
        }
        if (i > 0 && base_sorted[i] == base_sorted[i - 1]) {
            std::cerr << "ERROR: duplicate base pool prime " << base_sorted[i] << "\n";
            return 2;
        }
    }

    std::vector<uint64_t> core_sorted = cfg.core_primes;
    std::sort(core_sorted.begin(), core_sorted.end());
    for (size_t i = 0; i < core_sorted.size(); ++i) {
        if (!std::binary_search(base_sorted.begin(), base_sorted.end(), core_sorted[i])) {
            std::cerr << "ERROR: core prime not in base pool: " << core_sorted[i] << "\n";
            return 2;
        }
        if (i > 0 && core_sorted[i] == core_sorted[i - 1]) {
            std::cerr << "ERROR: duplicate core prime " << core_sorted[i] << "\n";
            return 2;
        }
    }

    // Build tail primes P_L \ C.
    std::vector<PrimeFibres> tail_fibres;
    for (uint64_t p : base_sorted) {
        if (!std::binary_search(core_sorted.begin(), core_sorted.end(), p)) {
            tail_fibres.push_back(build_prime_fibres(p, I, J));
        }
    }

    // Build core primes (preserve input order of core_primes for residue reporting).
    std::vector<CorePrime> core;
    core.reserve(cfg.core_primes.size());
    for (uint64_t p : cfg.core_primes) {
        core.push_back(build_core_prime(p, I, J, cfg.allow_empty_core));
    }

    if (cfg.mode == "at_center") {
        if (cfg.fixed_center_r.size() != core.size()) {
            std::cerr << "ERROR: fixed_center_r length mismatch\n";
            return 2;
        }
        std::vector<uint8_t> outside(n, 1);
        int U_size = 0;
        build_center_state(n, core, cfg.fixed_center_r, outside, U_size);
        int T_size = n - U_size;
        int tail_sum = 0;
        for (const auto& tf : tail_fibres) {
            tail_sum += residual_weight(tf, outside.data(), T_size);
        }
        int q_sum = 0;
        std::vector<int> q_weights;
        q_weights.reserve(cfg.fixed_q.size());
        for (uint64_t q : cfg.fixed_q) {
            if (q <= 3 || !is_prime_gmp(q)) {
                std::cerr << "ERROR: invalid q " << q << "\n";
                return 2;
            }
            if (std::binary_search(base_sorted.begin(), base_sorted.end(), q)) {
                std::cerr << "ERROR: q overlaps base pool: " << q << "\n";
                return 2;
            }
            PrimeFibres pf = build_prime_fibres(q, I, J);
            int wq = residual_weight(pf, outside.data(), T_size);
            q_weights.push_back(wq);
            q_sum += wq;
        }
        int total = U_size + tail_sum + q_sum;
        std::cout << "{\"mode\":\"at_center\",\"U_size\":" << U_size
                  << ",\"T_size\":" << T_size
                  << ",\"tail_sum\":" << tail_sum
                  << ",\"ext_sum\":" << q_sum
                  << ",\"B\":" << total
                  << ",\"center_r\":";
        print_int_vec_json(cfg.fixed_center_r);
        std::cout << ",\"ext_weights\":";
        print_int_vec_json(q_weights);
        std::cout << "}\n";
        return 0;
    }

    if (cfg.mode == "fixed_list") {
        std::vector<PrimeFibres> ext_fibres;
        ext_fibres.reserve(cfg.fixed_q.size());
        for (uint64_t q : cfg.fixed_q) {
            if (q <= 3 || !is_prime_gmp(q)) {
                std::cerr << "ERROR: invalid q " << q << "\n";
                return 2;
            }
            if (std::binary_search(base_sorted.begin(), base_sorted.end(), q)) {
                std::cerr << "ERROR: q overlaps base pool: " << q << "\n";
                return 2;
            }
            ext_fibres.push_back(build_prime_fibres(q, I, J));
        }

        const int nc = static_cast<int>(core.size());
        std::vector<int> r_cur(nc, 0);
        std::vector<int> best_r(nc, 0);
        std::vector<uint8_t> outside(n, 1);
        int best_B = -1, best_U = 0, best_tail = 0, best_ext = 0;
        uint64_t assignments = 0;

        auto dfs = [&](auto&& self, int idx) -> void {
            if (idx == nc) {
                ++assignments;
                int U_size = 0;
                build_center_state(n, core, r_cur, outside, U_size);
                int T_size = n - U_size;
                int tail_sum = 0;
                for (const auto& tf : tail_fibres) {
                    tail_sum += residual_weight(tf, outside.data(), T_size);
                }
                int ext_sum = 0;
                for (const auto& ef : ext_fibres) {
                    ext_sum += residual_weight(ef, outside.data(), T_size);
                }
                int B = U_size + tail_sum + ext_sum;
                if (B > best_B) {
                    best_B = B;
                    best_U = U_size;
                    best_tail = tail_sum;
                    best_ext = ext_sum;
                    best_r = r_cur;
                }
                return;
            }
            for (int r : core[idx].allowed_r) {
                r_cur[idx] = r;
                self(self, idx + 1);
            }
        };
        dfs(dfs, 0);

        std::cout << "{\"mode\":\"fixed_list\",\"n\":" << n
                  << ",\"assignments\":" << assignments
                  << ",\"K\":" << cfg.fixed_q.size()
                  << ",\"B\":" << best_B
                  << ",\"U_at_max\":" << best_U
                  << ",\"tail_at_max\":" << best_tail
                  << ",\"ext_at_max\":" << best_ext
                  << ",\"argmax_r\":";
        print_int_vec_json(best_r);
        std::cout << "}\n";
        return 0;
    }

    if (cfg.mode == "sweep_topk") {
        // Validate cand_pool (disjoint from base_pool, no duplicates, prime > 3)
        std::vector<uint64_t> cand_sorted = cfg.cand_pool;
        std::sort(cand_sorted.begin(), cand_sorted.end());
        for (size_t i = 0; i < cand_sorted.size(); ++i) {
            if (cand_sorted[i] <= 3 || !is_prime_gmp(cand_sorted[i])) {
                std::cerr << "ERROR: invalid cand prime " << cand_sorted[i] << "\n";
                return 2;
            }
            if (i > 0 && cand_sorted[i] == cand_sorted[i - 1]) {
                std::cerr << "ERROR: duplicate cand prime " << cand_sorted[i] << "\n";
                return 2;
            }
            if (std::binary_search(base_sorted.begin(), base_sorted.end(), cand_sorted[i])) {
                std::cerr << "ERROR: cand prime overlaps base pool: " << cand_sorted[i] << "\n";
                return 2;
            }
        }

        // Build non-singleton fibres for heavy primes in cand_pool.
        std::vector<PrimeFibres> heavy_cand;
        int max_excess_global = 0;
        for (uint64_t q : cand_sorted) {
            PrimeFibres pf = build_prime_fibres(q, I, J);
            if (pf.max_w > 1) {
                if (pf.max_w - 1 > max_excess_global) max_excess_global = pf.max_w - 1;
                heavy_cand.push_back(std::move(pf));
            }
        }

        const int k_min = cfg.k_min;
        const int k_max = cfg.k_max;
        const int num_k = k_max - k_min + 1;
        if (k_min < 0 || k_max < k_min) {
            std::cerr << "ERROR: invalid k_min/k_max\n";
            return 2;
        }

        const int nc = static_cast<int>(core.size());
        std::vector<int> r_cur(nc, 0);
        std::vector<uint8_t> outside(n, 1);

        std::vector<int> best_B(num_k, -1);
        std::vector<int> best_U(num_k, 0);
        std::vector<int> best_tail(num_k, 0);
        std::vector<int> best_ext(num_k, 0);
        std::vector<std::vector<int>> best_r(num_k, std::vector<int>(nc, 0));

        // Counting histogram for excess values 1..max_excess_global
        std::vector<int> hist(static_cast<size_t>(max_excess_global) + 1, 0);
        uint64_t assignments = 0;

        auto dfs = [&](auto&& self, int idx) -> void {
            if (idx == nc) {
                ++assignments;
                int U_size = 0;
                build_center_state(n, core, r_cur, outside, U_size);
                int T_size = n - U_size;
                int tail_sum = 0;
                for (const auto& tf : tail_fibres) {
                    tail_sum += residual_weight(tf, outside.data(), T_size);
                }

                if (T_size == 0) {
                    int base_val = U_size + tail_sum;
                    for (int ki = 0; ki < num_k; ++ki) {
                        if (base_val > best_B[ki]) {
                            best_B[ki] = base_val;
                            best_U[ki] = U_size;
                            best_tail[ki] = tail_sum;
                            best_ext[ki] = 0;
                            best_r[ki] = r_cur;
                        }
                    }
                    return;
                }

                std::fill(hist.begin(), hist.end(), 0);
                for (const auto& hf : heavy_cand) {
                    int wq = residual_weight(hf, outside.data(), T_size);
                    if (wq > 1) {
                        ++hist[static_cast<size_t>(wq - 1)];
                    }
                }

                // Walk histogram descending to accumulate top-K excess sums in O(max_excess + num_k).
                int e = max_excess_global;
                int rem_in_e = (e >= 1) ? hist[static_cast<size_t>(e)] : 0;
                int taken = 0;
                int excess_sum = 0;

                // Advance up to k_min
                while (taken < k_min && e >= 1) {
                    if (rem_in_e == 0) {
                        --e;
                        rem_in_e = (e >= 1) ? hist[static_cast<size_t>(e)] : 0;
                        continue;
                    }
                    int take = std::min(rem_in_e, k_min - taken);
                    excess_sum += take * e;
                    rem_in_e -= take;
                    taken += take;
                }

                for (int ki = 0; ki < num_k; ++ki) {
                    int K = k_min + ki;
                    while (taken < K && e >= 1) {
                        if (rem_in_e == 0) {
                            --e;
                            rem_in_e = (e >= 1) ? hist[static_cast<size_t>(e)] : 0;
                            continue;
                        }
                        int take = std::min(rem_in_e, K - taken);
                        excess_sum += take * e;
                        rem_in_e -= take;
                        taken += take;
                    }
                    int ext_sum = K + excess_sum;
                    int B = U_size + tail_sum + ext_sum;
                    if (B > best_B[ki]) {
                        best_B[ki] = B;
                        best_U[ki] = U_size;
                        best_tail[ki] = tail_sum;
                        best_ext[ki] = ext_sum;
                        best_r[ki] = r_cur;
                    }
                }
                return;
            }
            for (int r : core[idx].allowed_r) {
                r_cur[idx] = r;
                self(self, idx + 1);
            }
        };
        dfs(dfs, 0);

        std::cout << "{\"mode\":\"sweep_topk\",\"n\":" << n
                  << ",\"assignments\":" << assignments
                  << ",\"cand_pool_size\":" << cand_sorted.size()
                  << ",\"heavy_cand_count\":" << heavy_cand.size()
                  << ",\"k_min\":" << k_min << ",\"k_max\":" << k_max
                  << ",\"results\":[";
        for (int ki = 0; ki < num_k; ++ki) {
            if (ki) std::cout << ",";
            int K = k_min + ki;
            std::cout << "{\"K\":" << K
                      << ",\"B\":" << best_B[ki]
                      << ",\"U\":" << best_U[ki]
                      << ",\"tail\":" << best_tail[ki]
                      << ",\"ext\":" << best_ext[ki]
                      << ",\"argmax_r\":";
            print_int_vec_json(best_r[ki]);
            if (cfg.emit_top_q) {
                // Reconstruct maximizing top-K primes at best_r[ki]
                std::vector<uint8_t> out2(n, 1);
                int U2 = 0;
                build_center_state(n, core, best_r[ki], out2, U2);
                int T2 = n - U2;
                std::vector<std::pair<int, uint64_t>> ranked;
                ranked.reserve(heavy_cand.size());
                for (const auto& hf : heavy_cand) {
                    int wq = residual_weight(hf, out2.data(), T2);
                    if (wq > 1) ranked.emplace_back(-wq, hf.p);
                }
                std::sort(ranked.begin(), ranked.end());
                int show = std::min(K, static_cast<int>(ranked.size()));
                std::cout << ",\"top_q\":[";
                for (int j = 0; j < show; ++j) {
                    if (j) std::cout << ",";
                    std::cout << ranked[j].second;
                }
                std::cout << "],\"top_w\":[";
                for (int j = 0; j < show; ++j) {
                    if (j) std::cout << ",";
                    std::cout << (-ranked[j].first);
                }
                std::cout << "]";
            }
            std::cout << "}";
        }
        std::cout << "]}\n";
        return 0;
    }

    std::cerr << "ERROR: unknown mode " << cfg.mode << "\n";
    return 2;
}

TaskConfig parse_config(std::istream& in) {
    TaskConfig cfg;
    std::string tok;
    while (in >> tok) {
        if (tok == "grid") {
            in >> cfg.I >> cfg.J;
        } else if (tok == "allow_empty_core") {
            int v = 0;
            in >> v;
            cfg.allow_empty_core = (v != 0);
        } else if (tok == "emit_top_q") {
            int v = 0;
            in >> v;
            cfg.emit_top_q = (v != 0);
        } else if (tok == "base_pool") {
            size_t m = 0;
            in >> m;
            cfg.base_pool.resize(m);
            for (size_t i = 0; i < m; ++i) in >> cfg.base_pool[i];
        } else if (tok == "core") {
            size_t m = 0;
            in >> m;
            cfg.core_primes.resize(m);
            for (size_t i = 0; i < m; ++i) in >> cfg.core_primes[i];
        } else if (tok == "cand_pool") {
            size_t m = 0;
            in >> m;
            cfg.cand_pool.resize(m);
            for (size_t i = 0; i < m; ++i) in >> cfg.cand_pool[i];
        } else if (tok == "mode") {
            in >> cfg.mode;
        } else if (tok == "k_range") {
            in >> cfg.k_min >> cfg.k_max;
        } else if (tok == "center_r") {
            size_t m = 0;
            in >> m;
            cfg.fixed_center_r.resize(m);
            for (size_t i = 0; i < m; ++i) in >> cfg.fixed_center_r[i];
        } else if (tok == "fixed_q") {
            size_t m = 0;
            in >> m;
            cfg.fixed_q.resize(m);
            for (size_t i = 0; i < m; ++i) in >> cfg.fixed_q[i];
        } else if (tok == "sieve_range") {
            in >> cfg.sieve_q_min >> cfg.sieve_q_max;
        } else if (tok == "END") {
            break;
        } else {
            std::cerr << "ERROR: unknown config token: " << tok << "\n";
            std::exit(2);
        }
    }
    return cfg;
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 2) {
        std::ifstream fin(argv[1]);
        if (!fin) {
            std::cerr << "ERROR: cannot open " << argv[1] << "\n";
            return 1;
        }
        TaskConfig cfg = parse_config(fin);
        return run_task(cfg);
    }
    TaskConfig cfg = parse_config(std::cin);
    return run_task(cfg);
}
