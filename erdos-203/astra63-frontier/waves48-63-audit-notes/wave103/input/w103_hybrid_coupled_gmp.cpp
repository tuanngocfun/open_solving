#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <gmp.h>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

struct MpzBitset {
    mpz_t val;

    MpzBitset() { mpz_init(val); }
    ~MpzBitset() { mpz_clear(val); }

    MpzBitset(const MpzBitset& other) {
        mpz_init_set(val, other.val);
    }
    MpzBitset& operator=(const MpzBitset& other) {
        if (this != &other) {
            mpz_set(val, other.val);
        }
        return *this;
    }
    MpzBitset(MpzBitset&& other) noexcept {
        mpz_init(val);
        mpz_swap(val, other.val);
    }
    MpzBitset& operator=(MpzBitset&& other) noexcept {
        if (this != &other) {
            mpz_swap(val, other.val);
        }
        return *this;
    }

    void setbit(mp_bitcnt_t idx) { mpz_setbit(val, idx); }
    int popcount() const { return static_cast<int>(mpz_popcount(val)); }
};

struct PrimeData {
    int64_t q;
    std::vector<MpzBitset> all_masks;
    std::vector<int> all_residues;
    std::vector<MpzBitset> heavy_masks; // fibres with |A_{q,r} cap S| >= 2
    int max_w_S = 0;
};

static PrimeData build_prime_data(int64_t q, int R, int T) {
    PrimeData pd;
    pd.q = q;
    std::unordered_map<int64_t, size_t> idx_map;
    idx_map.reserve(static_cast<size_t>(std::min<int64_t>(q, static_cast<int64_t>(R) * T)));

    int64_t p2 = 1;
    mp_bitcnt_t pos = 0;
    for (int a = 0; a < R; ++a) {
        int64_t v = p2;
        for (int b = 0; b < T; ++b) {
            auto it = idx_map.find(v);
            if (it == idx_map.end()) {
                size_t id = pd.all_masks.size();
                idx_map[v] = id;
                MpzBitset bs;
                bs.setbit(pos);
                pd.all_masks.push_back(std::move(bs));
                pd.all_residues.push_back(static_cast<int>(v));
            } else {
                pd.all_masks[it->second].setbit(pos);
            }
            int64_t v2 = v >= q - v ? v - (q - v) : v + v;
            v = v2 >= q - v ? v2 - (q - v) : v2 + v;
            ++pos;
        }
        p2 = p2 >= q - p2 ? p2 - (q - p2) : p2 + p2;
    }

    pd.max_w_S = 0;
    for (const auto& m : pd.all_masks) {
        int c = m.popcount();
        if (c > pd.max_w_S) {
            pd.max_w_S = c;
        }
        if (c >= 2) {
            pd.heavy_masks.push_back(m);
        }
    }
    return pd;
}

static inline int max_weight_rem(const PrimeData& pd, const mpz_t rem, int rem_cnt, mpz_t scratch) {
    if (rem_cnt == 0) {
        return 0;
    }
    // Fibres of p > 3 partition S, so if rem is nonempty, max_r |A_{p,r} cap rem| >= 1.
    int best = 1;
    if (pd.max_w_S <= 1) {
        return best;
    }
    for (const auto& m : pd.heavy_masks) {
        mpz_and(scratch, m.val, rem);
        int c = static_cast<int>(mpz_popcount(scratch));
        if (c > best) {
            best = c;
        }
    }
    return best;
}

struct Result {
    int B_C = 0;
    int U_at_max = 0;
    int tail_at_max = 0;
    int assignments = 0;
    std::vector<int> argmax_res;
};

static void dfs_core(
    size_t idx,
    const std::vector<PrimeData>& core,
    const std::vector<PrimeData>& tail,
    const mpz_t full_mask,
    const mpz_t u_mask,
    int n,
    mpz_t rem_scratch,
    mpz_t and_scratch,
    std::vector<int>& cur_res,
    Result& res
) {
    if (idx == core.size()) {
        ++res.assignments;
        int u_cnt = static_cast<int>(mpz_popcount(u_mask));
        int rem_cnt = n - u_cnt;
        mpz_xor(rem_scratch, full_mask, u_mask);
        int t_sum = 0;
        for (const auto& pd : tail) {
            t_sum += max_weight_rem(pd, rem_scratch, rem_cnt, and_scratch);
        }
        if (u_cnt + t_sum > res.B_C) {
            res.B_C = u_cnt + t_sum;
            res.U_at_max = u_cnt;
            res.tail_at_max = t_sum;
            res.argmax_res = cur_res;
        }
        return;
    }

    const PrimeData& pd = core[idx];
    MpzBitset next_u;
    for (size_t j = 0; j < pd.all_masks.size(); ++j) {
        cur_res[idx] = pd.all_residues[j];
        mpz_ior(next_u.val, u_mask, pd.all_masks[j].val);
        dfs_core(idx + 1, core, tail, full_mask, next_u.val, n, rem_scratch, and_scratch, cur_res, res);
    }
}

int main(int argc, char** argv) {
    // Usage: ./hybrid_coupled_gmp R T n_core n_tail [core...] [tail...]
    if (argc < 5) {
        std::cerr << "Usage: hybrid_coupled_gmp R T n_core n_tail [core...] [tail...]\n";
        return 1;
    }
    int R = std::atoi(argv[1]);
    int T = std::atoi(argv[2]);
    int n_core = std::atoi(argv[3]);
    int n_tail = std::atoi(argv[4]);
    if (R <= 0 || T <= 0 || n_core < 0 || n_tail < 0) {
        std::cerr << "Invalid dimensions or counts\n";
        return 1;
    }
    if (argc != 5 + n_core + n_tail) {
        std::cerr << "Argument count mismatch\n";
        return 1;
    }
    int n = R * T;

    std::vector<PrimeData> core;
    std::vector<PrimeData> tail;
    core.reserve(static_cast<size_t>(n_core));
    tail.reserve(static_cast<size_t>(n_tail));

    for (int i = 0; i < n_core; ++i) {
        int64_t q = std::atoll(argv[5 + i]);
        if (q <= 3) {
            std::cerr << "Core prime must be > 3\n";
            return 1;
        }
        core.push_back(build_prime_data(q, R, T));
    }
    int sum_w_tail = 0;
    for (int i = 0; i < n_tail; ++i) {
        int64_t q = std::atoll(argv[5 + n_core + i]);
        if (q <= 3) {
            std::cerr << "Tail prime must be > 3\n";
            return 1;
        }
        PrimeData pd = build_prime_data(q, R, T);
        sum_w_tail += pd.max_w_S;
        tail.push_back(std::move(pd));
    }

    mpz_t full_mask, empty_mask, rem_scratch, and_scratch;
    mpz_inits(full_mask, empty_mask, rem_scratch, and_scratch, nullptr);
    for (int i = 0; i < n; ++i) {
        mpz_setbit(full_mask, static_cast<mp_bitcnt_t>(i));
    }

    std::vector<int> cur_res(static_cast<size_t>(n_core), 0);
    Result res;
    dfs_core(0, core, tail, full_mask, empty_mask, n, rem_scratch, and_scratch, cur_res, res);

    std::printf(
        "{\"R\":%d,\"T\":%d,\"n\":%d,\"B_C\":%d,\"gap\":%d,\"U_at_max\":%d,\"tail_at_max\":%d,"
        "\"sum_w_tail_S\":%d,\"assignments\":%d,\"argmax_res\":[",
        R, T, n, res.B_C, n - res.B_C, res.U_at_max, res.tail_at_max, sum_w_tail, res.assignments
    );
    for (size_t i = 0; i < res.argmax_res.size(); ++i) {
        if (i > 0) {
            std::printf(",");
        }
        std::printf("%d", res.argmax_res[i]);
    }
    std::printf("]}\n");

    mpz_clears(full_mask, empty_mask, rem_scratch, and_scratch, nullptr);
    return 0;
}
