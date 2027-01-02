#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

struct Result {
    uint64_t cases_checked = 0;
    uint64_t positives = 0;
    int min_opp_offset = 1000;
    bool has_witness = false;
    uint32_t wA = 0, wB = 0, wC = 0, wD = 0;
};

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

// Generate all bitmasks of size k in [0, n) using Gosper's hack, shifted by base_mask (which only uses bits not in free_bits)
static void gen_subsets_from_list(const std::vector<int>& elems, int k, std::vector<uint32_t>& out) {
    int n = (int)elems.size();
    out.clear();
    if (k < 0 || k > n) return;
    if (k == 0) {
        out.push_back(0);
        return;
    }
    std::vector<int> idx(k);
    for (int i = 0; i < k; ++i) idx[i] = i;
    while (true) {
        uint32_t m = 0;
        for (int i = 0; i < k; ++i) m |= (1u << elems[idx[i]]);
        out.push_back(m);
        int i = k - 1;
        while (i >= 0 && idx[i] == n - k + i) --i;
        if (i < 0) break;
        ++idx[i];
        for (int j = i + 1; j < k; ++j) idx[j] = idx[j - 1] + 1;
    }
}

// Exact exhaustive count for fixed B_mask, iterating A (optionally fixing 0 in A) and iterating the smaller of C (size c) or D (size d).
// If enumerate_all_positives == false, stops on first positive witness.
Result check_fixed_B(int q, int m, int alpha, int c, int d, uint32_t B_mask,
                     bool fix_zero_in_A, bool force_iterate_D, bool enumerate_all_positives) {
    Result res;
    if (c >= q || d >= q) {
        // Trivial cover: take C = F_q (if c >= q) or D = F_q (if d >= q)
        res.cases_checked = 1;
        res.positives = 1;
        res.min_opp_offset = 0;
        res.has_witness = true;
        // Take first alpha elements for A
        uint32_t A = 0;
        for (int i = 0; i < alpha; ++i) A |= (1u << i);
        res.wA = A;
        res.wB = B_mask;
        uint32_t full = (1u << q) - 1u;
        res.wC = (c >= q) ? full : 0;
        res.wD = (d >= q) ? full : 0;
        return res;
    }

    std::vector<int> a_elems;
    uint32_t a_base = 0;
    int a_need = alpha;
    if (fix_zero_in_A) {
        a_base = 1u;
        a_need = alpha - 1;
        for (int x = 1; x < q; ++x) a_elems.push_back(x);
    } else {
        for (int x = 0; x < q; ++x) a_elems.push_back(x);
    }
    std::vector<uint32_t> A_list;
    gen_subsets_from_list(a_elems, a_need, A_list);
    for (uint32_t& A : A_list) A |= a_base;

    std::vector<int> b_vals;
    for (int y = 0; y < q; ++y) {
        if (B_mask & (1u << y)) b_vals.push_back(y);
    }

    // Decide whether to iterate over D (size d) or C (size c)
    // To match Codex's exact case count for Row 4 (c=7, d=6) we iterate D;
    // for Row 48 (c=10, d=10) it's symmetric.
    auto nCr = [](int n, int k) -> uint64_t {
        if (k < 0 || k > n) return 0;
        if (k > n - k) k = n - k;
        uint64_t r = 1;
        for (int i = 0; i < k; ++i) r = r * (uint64_t)(n - i) / (uint64_t)(i + 1);
        return r;
    };
    bool iter_D = force_iterate_D || (nCr(q, d) <= nCr(q, c));
    int iter_k = iter_D ? d : c;
    int opp_limit = iter_D ? c : d;

    std::vector<int> all_elems(q);
    for (int i = 0; i < q; ++i) all_elems[i] = i;
    std::vector<uint32_t> iter_masks;
    gen_subsets_from_list(all_elems, iter_k, iter_masks);

    // Precompute for each x in [0, q) the bitmask of opp_offsets for each iter_offset?
    // Even faster: for a fixed A, compute for each x in A:
    //   proj[x][iter_offset] = ... actually there are only alpha * beta pairs,
    //   and for each iter_offset (0..q-1), we can store the bitmask of opp_offsets uncovered if this iter_offset is NOT chosen!
    // Because a pair (x, y) is uncovered by iter_set iff iter_offset(x,y) is NOT in iter_set!
    // So: opp_needed(iter_set) = OR over (t in ~iter_set) of opp_by_iter[t]!
    // Since iter_set has size k, ~iter_set has size q - k (VERY small! E.g. for q=13, c=10, q-k=3!).
    std::vector<int> comp_elems = all_elems;
    std::vector<uint32_t> comp_masks;
    gen_subsets_from_list(comp_elems, q - iter_k, comp_masks);
    uint32_t full = (1u << q) - 1u;

    uint32_t opp_by_iter[32];
    for (uint32_t A : A_list) {
        for (int t = 0; t < q; ++t) opp_by_iter[t] = 0;
        for (int x = 0; x < q; ++x) {
            if (!(A & (1u << x))) continue;
            for (int y : b_vals) {
                int s = (x + y) % q;
                int t = (x + m * y) % q;
                if (iter_D) {
                    opp_by_iter[t] |= (1u << s);
                } else {
                    opp_by_iter[s] |= (1u << t);
                }
            }
        }
        // Check all complements of size q - iter_k
        for (uint32_t cm : comp_masks) {
            res.cases_checked++;
            uint32_t opp_needed = 0;
            uint32_t tmp = cm;
            while (tmp) {
                int bit = __builtin_ctz(tmp);
                opp_needed |= opp_by_iter[bit];
                tmp &= tmp - 1u;
            }
            int pc = __builtin_popcount(opp_needed);
            if (pc < res.min_opp_offset) res.min_opp_offset = pc;
            if (pc <= opp_limit) {
                res.positives++;
                if (!res.has_witness) {
                    res.has_witness = true;
                    res.wA = A;
                    res.wB = B_mask;
                    uint32_t iter_set = full ^ cm;
                    // Pad opp_needed to opp_limit
                    uint32_t opp_set = opp_needed;
                    for (int i = 0; i < q && __builtin_popcount(opp_set) < opp_limit; ++i) {
                        if (!(opp_set & (1u << i))) opp_set |= (1u << i);
                    }
                    if (iter_D) {
                        res.wD = iter_set;
                        res.wC = opp_set;
                    } else {
                        res.wC = iter_set;
                        res.wD = opp_set;
                    }
                    if (!enumerate_all_positives) return res;
                }
            }
        }
    }
    return res;
}

int main(int argc, char** argv) {
    if (argc < 7) {
        std::cerr << "Usage: " << argv[0] << " q m alpha beta c d [norm|raw|first]\n";
        return 1;
    }
    int q = std::stoi(argv[1]);
    int m = std::stoi(argv[2]);
    int alpha = std::stoi(argv[3]);
    int beta = std::stoi(argv[4]);
    int c = std::stoi(argv[5]);
    int d = std::stoi(argv[6]);
    std::string mode = (argc >= 8) ? argv[7] : "norm";

    if (beta > q) {
        std::cout << "TRIVIAL_BETA_EXCEEDS_Q cases=0 positives=0 min_opp=-1\n";
        return 0;
    }
    if (beta == q) {
        uint32_t B = (1u << q) - 1u;
        bool fix0 = (mode != "raw");
        bool enum_all = (mode != "first");
        Result r = check_fixed_B(q, m, alpha, c, d, B, fix0, false, enum_all);
        std::cout << (r.positives > 0 ? "POSITIVE_CONTROL" : "LOCAL_OBSTRUCTION")
                  << " cases=" << r.cases_checked
                  << " positives=" << r.positives
                  << " min_opp=" << r.min_opp_offset;
        if (r.has_witness) {
            std::cout << " A=" << mask_to_str(r.wA, q)
                      << " B=" << mask_to_str(r.wB, q)
                      << " C=" << mask_to_str(r.wC, q)
                      << " D=" << mask_to_str(r.wD, q);
        }
        std::cout << "\n";
        return 0;
    }
    if (beta == q - 2) {
        // Fix B = F_q \ {0, 1} by affine symmetry y -> k*y + s
        uint32_t B = ((1u << q) - 1u) ^ 3u;
        bool fix0 = (mode != "raw");
        bool enum_all = (mode != "first");
        bool force_D = (d <= c);
        Result r = check_fixed_B(q, m, alpha, c, d, B, fix0, force_D, enum_all);
        std::cout << (r.positives > 0 ? "POSITIVE_CONTROL" : "LOCAL_OBSTRUCTION")
                  << " cases=" << r.cases_checked
                  << " positives=" << r.positives
                  << " min_opp=" << r.min_opp_offset;
        if (r.has_witness) {
            std::cout << " A=" << mask_to_str(r.wA, q)
                      << " B=" << mask_to_str(r.wB, q)
                      << " C=" << mask_to_str(r.wC, q)
                      << " D=" << mask_to_str(r.wD, q);
        }
        std::cout << "\n";
        return 0;
    }

    std::cout << "UNSUPPORTED_BETA_GAP q=" << q << " beta=" << beta << "\n";
    return 0;
}
