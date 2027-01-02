#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static inline std::string mask_to_str(uint32_t m, int q) {
    std::ostringstream oss;
    oss << "{";
    bool first = true;
    for (int i = 0; i < q; ++i) {
        if (m & (1u << i)) {
            if (!first) oss << ",";
            oss << i;
            first = false;
        }
    }
    oss << "}";
    return oss.str();
}

// Verify a cover (A, B, C, D) directly by checking every (x,y) in A x B
bool verify_cover(int q, int m, uint32_t A, uint32_t B, uint32_t C, uint32_t D) {
    for (int x = 0; x < q; ++x) {
        if (!(A & (1u << x))) continue;
        for (int y = 0; y < q; ++y) {
            if (!(B & (1u << y))) continue;
            int s = (x + y) % q;
            int t = (x + m * y) % q;
            if (!((C & (1u << s)) || (D & (1u << t)))) return false;
        }
    }
    return true;
}

// For fixed A, B, compute opp_by_iter[t] (if iter_D, t = x+my, s = x+y)
// Greedily pick k offsets for iter_set to minimize |opp_needed|, or use exact DFS for small q-k
bool test_AB_exact_greedy(int q, int m, int c, int d, uint32_t A, uint32_t B, uint32_t& outC, uint32_t& outD) {
    bool iter_D = (d <= c);
    int k = iter_D ? d : c;
    int opp_lim = iter_D ? c : d;
    int miss = q - k;
    uint32_t full = (1u << q) - 1u;

    uint32_t opp_by[32] = {0};
    for (int x = 0; x < q; ++x) {
        if (!(A & (1u << x))) continue;
        for (int y = 0; y < q; ++y) {
            if (!(B & (1u << y))) continue;
            int s = (x + y) % q;
            int t = (x + m * y) % q;
            if (iter_D) opp_by[t] |= (1u << s);
            else opp_by[s] |= (1u << t);
        }
    }

    // DFS to pick `miss` indices from [0, q) whose OR has popcount <= opp_lim
    uint32_t chosen_cm = 0;
    auto dfs = [&](auto&& self, int start, int rem, uint32_t cur_or) -> bool {
        if (__builtin_popcount(cur_or) > opp_lim) return false;
        if (rem == 0) {
            uint32_t iter_set = full ^ chosen_cm;
            uint32_t opp_set = cur_or;
            for (int i = 0; i < q && __builtin_popcount(opp_set) < opp_lim; ++i) {
                if (!(opp_set & (1u << i))) opp_set |= (1u << i);
            }
            if (iter_D) { outD = iter_set; outC = opp_set; }
            else { outC = iter_set; outD = opp_set; }
            return true;
        }
        if (q - start < rem) return false;
        for (int i = start; i <= q - rem; ++i) {
            uint32_t nxt = cur_or | opp_by[i];
            if (__builtin_popcount(nxt) <= opp_lim) {
                chosen_cm |= (1u << i);
                if (self(self, i + 1, rem - 1, nxt)) return true;
                chosen_cm ^= (1u << i);
            }
        }
        return false;
    };

    // Only run full DFS if C(q, miss) is modest or pruned heavily; cap nodes
    if (miss <= 3) {
        return dfs(dfs, 0, miss, 0);
    }

    // For larger miss, also try exact DFS with node cap!
    int nodes = 0;
    auto dfs_cap = [&](auto&& self, int start, int rem, uint32_t cur_or) -> bool {
        if (++nodes > 50000) return false;
        if (__builtin_popcount(cur_or) > opp_lim) return false;
        if (rem == 0) {
            uint32_t iter_set = full ^ chosen_cm;
            uint32_t opp_set = cur_or;
            for (int i = 0; i < q && __builtin_popcount(opp_set) < opp_lim; ++i) {
                if (!(opp_set & (1u << i))) opp_set |= (1u << i);
            }
            if (iter_D) { outD = iter_set; outC = opp_set; }
            else { outC = iter_set; outD = opp_set; }
            return true;
        }
        if (q - start < rem) return false;
        for (int i = start; i <= q - rem; ++i) {
            uint32_t nxt = cur_or | opp_by[i];
            if (__builtin_popcount(nxt) <= opp_lim) {
                chosen_cm |= (1u << i);
                if (self(self, i + 1, rem - 1, nxt)) return true;
                chosen_cm ^= (1u << i);
            }
        }
        return false;
    };
    if (dfs_cap(dfs_cap, 0, miss, 0)) return true;

    // Also try greedy: add indices minimizing popcount increase
    uint32_t cur_or = 0;
    uint32_t cm = 0;
    for (int step = 0; step < miss; ++step) {
        int best_i = -1, best_pc = 100;
        for (int i = 0; i < q; ++i) {
            if (cm & (1u << i)) continue;
            int pc = __builtin_popcount(cur_or | opp_by[i]);
            if (pc < best_pc) { best_pc = pc; best_i = i; }
        }
        if (best_i < 0 || best_pc > opp_lim) return false;
        cm |= (1u << best_i);
        cur_or |= opp_by[best_i];
    }
    uint32_t iter_set = full ^ cm;
    uint32_t opp_set = cur_or;
    for (int i = 0; i < q && __builtin_popcount(opp_set) < opp_lim; ++i) {
        if (!(opp_set & (1u << i))) opp_set |= (1u << i);
    }
    if (iter_D) { outD = iter_set; outC = opp_set; }
    else { outC = iter_set; outD = opp_set; }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 7) return 1;
    int q = std::stoi(argv[1]);
    int m = std::stoi(argv[2]);
    int alpha = std::stoi(argv[3]);
    int beta = std::stoi(argv[4]);
    int c = std::stoi(argv[5]);
    int d = std::stoi(argv[6]);

    // 1. Try AP + AP families: A = {0, a1, 2*a1, ...}, B = {0, b1, 2*b1, ...}
    for (int da = 1; da < q; ++da) {
        uint32_t A = 0;
        for (int i = 0; i < alpha; ++i) A |= (1u << ((i * da) % q));
        for (int db = 1; db < q; ++db) {
            uint32_t B = 0;
            for (int j = 0; j < beta; ++j) B |= (1u << ((j * db) % q));
            uint32_t C = 0, D = 0;
            if (test_AB_exact_greedy(q, m, c, d, A, B, C, D) && verify_cover(q, m, A, B, C, D)) {
                std::cout << "POSITIVE_WITNESS_FOUND(AP) A=" << mask_to_str(A, q)
                          << " B=" << mask_to_str(B, q)
                          << " C=" << mask_to_str(C, q)
                          << " D=" << mask_to_str(D, q) << "\n";
                return 0;
            }
        }
    }

    // 2. Try randomized search (20,000 trials)
    std::mt19937 rng(42);
    std::vector<int> perm(q);
    for (int i = 0; i < q; ++i) perm[i] = i;
    for (int trial = 0; trial < 20000; ++trial) {
        std::shuffle(perm.begin(), perm.end(), rng);
        uint32_t A = 0;
        for (int i = 0; i < alpha; ++i) A |= (1u << perm[i]);
        std::shuffle(perm.begin(), perm.end(), rng);
        uint32_t B = 0;
        for (int j = 0; j < beta; ++j) B |= (1u << perm[j]);
        uint32_t C = 0, D = 0;
        if (test_AB_exact_greedy(q, m, c, d, A, B, C, D) && verify_cover(q, m, A, B, C, D)) {
            std::cout << "POSITIVE_WITNESS_FOUND(RAND) A=" << mask_to_str(A, q)
                      << " B=" << mask_to_str(B, q)
                      << " C=" << mask_to_str(C, q)
                      << " D=" << mask_to_str(D, q) << "\n";
            return 0;
        }
    }
    std::cout << "NO_WITNESS_FOUND_HEURISTIC\n";
    return 0;
}
