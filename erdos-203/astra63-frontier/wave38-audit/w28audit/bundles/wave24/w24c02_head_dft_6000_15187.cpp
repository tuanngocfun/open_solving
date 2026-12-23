// Wave 24C-02: Exact 1D Head DFT (5|e, 7|e) Split on (6000, 15187) for Model B.
// Strictly pure-integer __int128 arithmetic: ZERO float/double/long double/cmath.
// Scale B = 10^16 for complex ball arithmetic, directed rounding to S = 10^24.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

static constexpr i64 B_VAL = 10000000000000000LL; // 10^16
static constexpr i128 B_128 = (i128)B_VAL;
static constexpr i128 B2_128 = B_128 * B_128; // 10^32
static constexpr i128 S_SCALE_MUL = 100000000LL; // S / B = 10^8
static constexpr i128 S_128 = B_128 * S_SCALE_MUL; // 10^24
static constexpr int E_CUT = 5000000;
static constexpr int DMAX = 500;
static constexpr int N_BKT = 12;

static inline i128 iabs128(i128 x) { return x < 0 ? -x : x; }

// Floor division for possibly negative numerator, positive denominator
static inline i128 fdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r < 0) q -= 1;
    return q;
}

// Ceil division for possibly negative numerator, positive denominator
static inline i128 cdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r > 0) q += 1;
    return q;
}

// Pure-integer floor(sqrt(x)) for u128 (zero floats!)
static inline u128 isqrt_u128(u128 x) {
    if (x == 0) return 0;
    u128 lo = 1;
    u128 hi = (u128)1 << 64; // max sqrt(u128) < 2^64
    while (lo < hi) {
        u128 mid = lo + ((hi - lo + 1) >> 1);
        if (mid <= x / mid) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

// Exact integer floor(num * 10^32 / den) with num >= 0, den > 0, using base-10 long division.
// Requires den < 2^124 (~2.1e37) so rem * 10 never overflows u128.
static inline u128 div_mul_B2_u128(u128 num, u128 den) {
    u128 q = num / den;
    u128 r = num % den;
    for (int i = 0; i < 32; i++) {
        // r < den < 2^124 => r * 10 < 2^128
        u128 nr = r * 10;
        u128 d = nr / den;
        r = nr % den;
        q = q * 10 + d;
    }
    return q;
}

struct Ball {
    i64 r, i, e;
};

struct Ball128 {
    i128 r, i, e;
};

static inline Ball b_from_frac(i64 p, i64 q) {
    i128 num = (i128)p * B_128;
    i128 re = fdiv128(num, q);
    i128 rem = num - re * q;
    return Ball{(i64)re, 0, rem == 0 ? 0 : 1};
}

static inline Ball b_add(const Ball& a, const Ball& b) {
    return Ball{a.r + b.r, a.i + b.i, a.e + b.e};
}

static inline Ball b_sub(const Ball& a, const Ball& b) {
    return Ball{a.r - b.r, a.i - b.i, a.e + b.e};
}

static inline Ball b_mul(const Ball& a, const Ball& b) {
    i128 pr = (i128)a.r * b.r - (i128)a.i * b.i;
    i128 pi = (i128)a.r * b.i + (i128)a.i * b.r;
    i128 nr = fdiv128(pr, B_128);
    i128 ni = fdiv128(pi, B_128);
    if (a.e == 0 && b.e == 0) {
        i64 err = (pr == nr * B_128 && pi == ni * B_128) ? 0 : 2;
        return Ball{(i64)nr, (i64)ni, err};
    }
    i128 m1 = iabs128(a.r) + iabs128(a.i);
    i128 m2 = iabs128(b.r) + iabs128(b.i);
    i128 err = cdiv128((i128)a.e * m2 + (i128)b.e * m1 + (i128)a.e * b.e, B_128) + 2;
    return Ball{(i64)nr, (i64)ni, (i64)err};
}

static inline Ball b_scale_frac(const Ball& a, i128 p, i128 q) {
    i128 nr = fdiv128((i128)a.r * p, q);
    i128 ni = fdiv128((i128)a.i * p, q);
    i128 ap = p >= 0 ? p : -p;
    i128 err = cdiv128((i128)a.e * ap, q) + 2;
    return Ball{(i64)nr, (i64)ni, (i64)err};
}

// Pure-integer complex ball reciprocal 1 / (ar + i*ai ± ae) at scale B_VAL (zero floats!).
static inline Ball b_inv_safe128(i128 ar, i128 ai, i128 ae) {
    i128 mx = std::max(iabs128(ar), iabs128(ai));
    if (mx == 0) {
        std::cerr << "b_inv_safe128: zero\n";
        std::exit(1);
    }
    // Scale by power of 10 so |sr|, |si| < 10^16 (d2 < 2e32, k*d2 < 2e36 < 2^124 for k <= 10^4)
    i128 k = 1;
    while (mx / k >= B_128) k *= 10;
    i128 sr = ar / k;
    i128 si = ai / k;
    i128 se = cdiv128(ae, k) + 2; // rounding error <= 1 on each of sr, si
    u128 d2 = (u128)(sr * sr + si * si);
    u128 mod_lo = isqrt_u128(d2);
    if (mod_lo <= (u128)se) {
        std::cerr << "b_inv_safe128: contains zero\n";
        std::exit(1);
    }
    u128 L = mod_lo - (u128)se;
    u128 den = d2 * (u128)k;
    // Compute nr ≈ ar * B^2 / (ar^2 + ai^2) = sr * B^2 / (k * d2)
    i128 nr = (i128)div_mul_B2_u128((u128)iabs128(sr), den);
    if (sr < 0) nr = -nr;
    i128 ni = (i128)div_mul_B2_u128((u128)iabs128(si), den);
    if (si > 0) ni = -ni; // conjugate sign: -ai

    // Exact rigorous residual |(nr + i*ni)*(ar + i*ai) - B^2|
    i128 res_r = nr * ar - ni * ai - B2_128;
    i128 res_i = nr * ai + ni * ar;
    i128 res_l1 = iabs128(res_r) + iabs128(res_i);
    i128 mod_z_lo = (i128)L * k;
    i128 n_l1 = iabs128(nr) + iabs128(ni);
    i128 err = cdiv128(res_l1 + n_l1 * ae, mod_z_lo) + 2;
    if (err < 0 || err > B_VAL) {
        std::cerr << "b_inv_safe128: residual too large\n";
        std::exit(1);
    }
    return Ball{(i64)nr, (i64)ni, (i64)err};
}

static inline Ball local_f_1d_q(i64 q, const Ball& x) {
    i128 qxr = (i128)q * B_128 - (i128)x.r;
    i128 qxi = -(i128)x.i;
    i128 qxe = (i128)x.e;
    return b_mul(x, b_inv_safe128(qxr, qxi, qxe));
}

// local_f_1d_ball(r, k, x, D=20/17)
static inline Ball local_f_1d(i64 r, int k, const Ball& x) {
    i128 rxr = (i128)r * B_128 - (i128)x.r;
    i128 rxi = -(i128)x.i;
    i128 rxe = (i128)x.e;
    Ball inv_rx = b_inv_safe128(rxr, rxi, rxe);
    Ball Dx = b_scale_frac(x, 20, 17);
    if (k == 0) {
        Ball one{B_VAL, 0, 0};
        return b_add(one, b_mul(Dx, inv_rx));
    }
    Ball xp = x;
    for (int t = 1; t < k; t++) xp = b_mul(xp, x);
    Ball Dxp = b_scale_frac(xp, 20, 17);
    Ball num = b_mul(Dxp, inv_rx);
    i128 rpow = 1;
    for (int t = 0; t < k - 1; t++) rpow *= r;
    return b_scale_frac(num, 1, rpow);
}

// Exact rational rho_exact(A, B) for A in 0..3, B in 0..2
static std::pair<i64, i64> rho_frac(int a, int b) {
    if (a == 0 && b == 0) return {1, 1};
    if (a == 0 && b == 1) return {350, 269};
    if (a == 0 && b == 2) return {5913, 4514};
    if (a == 1 && b == 0) return {7596, 5135};
    if (a == 1 && b == 1) return {17712, 9467};
    if (a == 1 && b == 2) return {17712, 9467};
    if (a == 2 && b == 0) return {7704, 4759};
    if (a == 2 && b == 1) return {756, 383};
    if (a == 2 && b == 2) return {756, 383};
    if (a == 3 && b == 0) return {7704, 4747};
    if (a == 3 && b == 1) return {756, 383};
    if (a == 3 && b == 2) return {756, 383};
    std::cerr << "Invalid bucket (" << a << "," << b << ")\n";
    std::exit(1);
}

static inline i128 pow_mod_u64(u64 a, u64 e, u64 m) {
    u64 res = 1 % m;
    u64 base = a % m;
    while (e > 0) {
        if (e & 1) res = (u64)(((u128)res * base) % m);
        e >>= 1;
        base = (u64)(((u128)base * base) % m);
    }
    return (i128)res;
}

static std::string fmt_128(i128 x) {
    if (x == 0) return "0";
    bool neg = x < 0;
    if (neg) x = -x;
    std::string s;
    while (x > 0) { s.push_back('0' + (int)(x % 10)); x /= 10; }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

// Compute dot(bvec, tab) -> [lo_S, hi_S] at scale S = 10^24
static inline std::pair<i128, i128> dot_re_interval_S(
    const std::vector<Ball>& bvec, const std::vector<Ball>& tab, int M) {
    i128 re_sum = 0;
    i128 rad_sum = 0;
    for (int c = 0; c < M; c++) {
        const Ball& bv = bvec[c];
        const Ball& tv = tab[c];
        i128 bm = iabs128(bv.r) + iabs128(bv.i);
        i128 tm = iabs128(tv.r) + iabs128(tv.i);
        re_sum += fdiv128((i128)bv.r * tv.r - (i128)bv.i * tv.i, B_128);
        rad_sum += cdiv128((i128)bv.e * tm + (i128)tv.e * bm + (i128)bv.e * tv.e, B_128) + 2;
    }
    i128 lo_B = re_sum - rad_sum;
    i128 hi_B = re_sum + rad_sum;
    return {lo_B, hi_B};
}

// Exact integer factorization for small d <= DMAX=500
static std::vector<std::pair<int, int>> factor_small(int n) {
    std::vector<std::pair<int, int>> res;
    for (int p : {2, 3}) {
        int k = 0;
        while (n % p == 0) { n /= p; k++; }
        if (k) res.push_back({p, k});
    }
    for (int p = 5; p * p <= n; p += 6) {
        for (int off : {0, 2}) {
            int d = p + off;
            if (d * d > n) break;
            if (n % d == 0) {
                int k = 0;
                while (n % d == 0) { n /= d; k++; }
                res.push_back({d, k});
            }
        }
    }
    if (n > 1) res.push_back({n, 1});
    return res;
}

static inline int bucket_idx(int ac, int bc) {
    return ac * 3 + bc;
}

// Smooth order recursion (matches w15b03_heavy16.smooth_orders)
struct OrderRec {
    int e;
    std::vector<std::pair<int, int>> fac;
};

static void gen_smooth(int q, int limit, const std::vector<int>& prior,
                       int u, int start, std::vector<std::pair<int, int>>& fac,
                       std::vector<OrderRec>& out) {
    {
        i64 e = (i64)q * u;
        while (e <= E_CUT) {
            out.push_back(OrderRec{(int)e, fac});
            e *= q;
        }
    }
    for (size_t j = start; j < prior.size(); j++) {
        int r = prior[j];
        if (r > limit / u) break;
        if (!fac.empty() && fac.back().first == r) {
            fac.back().second++;
            gen_smooth(q, limit, prior, u * r, (int)j, fac, out);
            fac.back().second--;
        } else {
            fac.push_back({r, 1});
            gen_smooth(q, limit, prior, u * r, (int)j, fac, out);
            fac.pop_back();
        }
    }
}

static void gen_div_weights(const std::vector<std::pair<int, int>>& fac, size_t idx,
                            int cur_d, i128 h_num, i128 h_den,
                            std::vector<std::tuple<int, i128, i128>>& out) {
    if (cur_d > DMAX) return;
    if (idx == fac.size()) {
        out.push_back({cur_d, h_num, h_den});
        return;
    }
    int r = fac[idx].first;
    int k = fac[idx].second;
    // j = 0: factor (1, 1)
    gen_div_weights(fac, idx + 1, cur_d, h_num, h_den, out);
    // D_r = 1 if r in {2,3}, else 20/17
    i128 dr_n = (r <= 3) ? 1 : 20;
    i128 dr_d = (r <= 3) ? 1 : 17;
    i128 rpow = 1;
    for (int j = 1; j <= k; j++) {
        i128 prev = rpow;
        rpow *= r;
        if (rpow > DMAX / cur_d) break;
        // hj = r / D - 1 (j==1) else (r^j - r^(j-1)) / D
        i128 hj_n, hj_d;
        if (j == 1) {
            hj_n = (i128)r * dr_d - dr_n;
            hj_d = dr_n;
        } else {
            hj_n = (rpow - prev) * dr_d;
            hj_d = dr_n;
        }
        gen_div_weights(fac, idx + 1, cur_d * (int)rpow, h_num * hj_n, h_den * hj_d, out);
    }
}

int main(int argc, char** argv) {
    const char* in_bin = argc > 1 ? argv[1] : "w24c02_basis.bin";
    const char* out_txt = argc > 2 ? argv[2] : "w24c02_head_dft_6000_15187_out.txt";
    auto t0 = std::chrono::steady_clock::now();

    std::ifstream f(in_bin, std::ios::binary);
    if (!f) { std::cerr << "Cannot open " << in_bin << "\n"; return 1; }
    int32_t M, n_bkt, n_small, n_mid, n_targ, dmax_in;
    f.read((char*)&M, 4); f.read((char*)&n_bkt, 4);
    f.read((char*)&n_small, 4); f.read((char*)&n_mid, 4);
    f.read((char*)&n_targ, 4); f.read((char*)&dmax_in, 4);
    if (n_bkt != N_BKT || dmax_in != DMAX) {
        std::cerr << "Header mismatch\n"; return 1;
    }
    std::vector<std::pair<int32_t, int32_t>> buckets(n_bkt);
    f.read((char*)buckets.data(), n_bkt * 8);
    std::vector<int32_t> small_odd_ps(n_small), mid_tail_init_ps(n_mid), target_qs(n_targ);
    f.read((char*)small_odd_ps.data(), n_small * 4);
    f.read((char*)mid_tail_init_ps.data(), n_mid * 4);
    f.read((char*)target_qs.data(), n_targ * 4);
    std::vector<Ball> psi(M * M);
    f.read((char*)psi.data(), M * M * sizeof(Ball));
    // base_1d_bucket_ball: [a_d in 0..8][b_d in 0..5][ui in 0..11][c in 0..M-1]
    std::vector<std::vector<Ball>> base_bkt(9 * 6 * N_BKT, std::vector<Ball>(M));
    for (int a_d = 0; a_d <= 8; a_d++) {
        for (int b_d = 0; b_d <= 5; b_d++) {
            for (int ui = 0; ui < N_BKT; ui++) {
                int idx = (a_d * 6 + b_d) * N_BKT + ui;
                f.read((char*)base_bkt[idx].data(), M * sizeof(Ball));
            }
        }
    }
    f.close();

    // Sieve primes up to 6 * E_CUT + 10 for exact primality check
    int sieve_lim = 6 * E_CUT + 10;
    std::vector<uint8_t> is_prime(sieve_lim + 1, 1);
    is_prime[0] = is_prime[1] = 0;
    for (int p = 2; (i64)p * p <= sieve_lim; p++) {
        if (is_prime[p]) {
            for (int k = p * p; k <= sieve_lim; k += p) is_prime[k] = 0;
        }
    }
    std::vector<int> all_primes_up_to_max;
    for (int p = 2; p <= target_qs.back(); p++) {
        if (is_prime[p]) all_primes_up_to_max.push_back(p);
    }

    // Precompute exact rho_lo_B and rho_hi_B at scale B = 10^16 (B^2 = 10^32 << i128 max 1.7e38)
    i128 rho_lo_S[4][3], rho_hi_S[4][3];
    for (int a = 0; a < 4; a++) {
        for (int b = 0; b < 3; b++) {
            auto [num, den] = rho_frac(a, b);
            rho_lo_S[a][b] = fdiv128((i128)num * B_128, den);
            rho_hi_S[a][b] = cdiv128((i128)num * B_128, den);
        }
    }

    // Precompute odd_w_lo_B, odd_w_hi_B for (20/17)^k at scale B = 10^16
    i128 odd_w_lo_S[16], odd_w_hi_S[16];
    i128 num20 = 1, den17 = 1;
    for (int k = 0; k < 16; k++) {
        odd_w_lo_S[k] = fdiv128(num20 * B_128, den17);
        odd_w_hi_S[k] = cdiv128(num20 * B_128, den17);
        num20 *= 20;
        den17 *= 17;
    }

    // Precompute f0_small[r] for r in small_odd_ps (5 <= r <= 500)
    std::map<int, std::vector<Ball>> f0_small;
    for (int r : small_odd_ps) {
        int rmod = r % M;
        std::vector<Ball> arr(M);
        for (int c = 0; c < M; c++) arr[c] = local_f_1d(r, 0, psi[c * M + rmod]);
        f0_small[r] = std::move(arr);
    }
    Ball one{B_VAL, 0, 0};
    Ball zero{0, 0, 0};
    // f5_hit = f0_small[5] - 1, f7_hit = f0_small[7] - 1
    std::vector<Ball> f5_hit(M), f7_hit(M);
    for (int c = 0; c < M; c++) {
        f5_hit[c] = b_sub(f0_small[5][c], one);
        f7_hit[c] = b_sub(f0_small[7][c], one);
    }

    // Initialize tail_odd = prod_{500 < r <= 6000} f_1d(r, 0)
    std::vector<Ball> tail_odd(M, one);
    for (int r : mid_tail_init_ps) {
        int rmod = r % M;
        for (int c = 0; c < M; c++) {
            tail_odd[c] = b_mul(tail_odd[c], local_f_1d(r, 0, psi[c * M + rmod]));
        }
    }

    // Caches
    std::map<std::vector<int>, std::vector<Ball>> small_excl_no57_cache;
    std::map<std::pair<int, int>, std::vector<Ball>> fv_cache;
    auto get_fv = [&](int r, int v) -> const std::vector<Ball>& {
        auto key = std::make_pair(r, v);
        auto it = fv_cache.find(key);
        if (it == fv_cache.end()) {
            int rmod = r % M;
            std::vector<Ball> arr(M);
            for (int c = 0; c < M; c++) arr[c] = local_f_1d(r, v, psi[c * M + rmod]);
            it = fv_cache.emplace(key, std::move(arr)).first;
        }
        return it->second;
    };

    auto get_small_excl_no57 = [&](const std::vector<int>& odd_primes_no57) -> const std::vector<Ball>& {
        auto it = small_excl_no57_cache.find(odd_primes_no57);
        if (it == small_excl_no57_cache.end()) {
            std::vector<Ball> tab(M, one);
            for (int r : small_odd_ps) {
                if (r == 5 || r == 7) continue;
                if (std::binary_search(odd_primes_no57.begin(), odd_primes_no57.end(), r)) continue;
                const auto& arr = f0_small[r];
                for (int c = 0; c < M; c++) tab[c] = b_mul(tab[c], arr[c]);
            }
            it = small_excl_no57_cache.emplace(odd_primes_no57, std::move(tab)).first;
        }
        return it->second;
    };

    std::ofstream out(out_txt);
    out << "# q C_rho_lo_S C_rho_hi_S C_rho_35_lo_S C_rho_35_hi_S n_bad_orders n_divs\n";

    auto t1 = std::chrono::steady_clock::now();
    std::cerr << "Initialized in " << std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count() << " ms\n";

    for (int tq = 0; tq < n_targ; tq++) {
        int q = target_qs[tq];
        int qmod = q % M;

        // 1. Enumerate smooth orders e <= E_CUT divisible by q
        std::vector<int> prior;
        for (int p : all_primes_up_to_max) {
            if (p >= q) break;
            prior.push_back(p);
        }
        std::vector<OrderRec> orders;
        std::vector<std::pair<int, int>> tmp_fac;
        gen_smooth(q, E_CUT / q, prior, 1, 0, tmp_fac, orders);

        // Accumulate x_{d, u, s} in [x_lo_S, x_hi_S]
        // s = (5|e) | ((7|e) << 1) in {0, 1, 2, 3}
        struct DX {
            i128 x_lo[N_BKT][4];
            i128 x_hi[N_BKT][4];
            i128 h_lo_S;
            i128 h_hi_S;
            bool has_bad;
            DX() : h_lo_S(0), h_hi_S(0), has_bad(false) {
                for (int u = 0; u < N_BKT; u++)
                    for (int s = 0; s < 4; s++) { x_lo[u][s] = 0; x_hi[u][s] = 0; }
            }
        };
        std::map<int, DX> dmap;
        int n_bad_orders = 0;

        for (const auto& rec : orders) {
            int e = rec.e;
            int a = 0, b = 0, k_odd = 0;
            bool has5 = false, has7 = false;
            for (const auto& [r, pw] : rec.fac) {
                if (r == 2) a = pw;
                else if (r == 3) b = pw;
                else {
                    k_odd++;
                    if (r == 5) has5 = true;
                    else if (r == 7) has7 = true;
                }
            }
            int bs[2];
            int nbs = 0;
            if (a >= 1 && !(a >= 3 && b >= 1)) bs[nbs++] = 1;
            if ((a >= 2 && b >= 1) || (a == 0 && b == 0)) bs[nbs++] = 2;

            int k_bad = 0;
            for (int bi = 0; bi < nbs; bi++) {
                i64 p = (i64)bs[bi] * e + 1;
                if (p % 5 == 0 || p % 7 == 0 || p % 11 == 0) continue;
                bool bad = false;
                if (!is_prime[p]) bad = true;
                else if (pow_mod_u64(2, e, p) != 1 || pow_mod_u64(3, e, p) != 1) bad = true;
                else {
                    if (pow_mod_u64(2, e / q, p) == 1 && pow_mod_u64(3, e / q, p) == 1) bad = true;
                    if (!bad) {
                        for (const auto& [r, pw] : rec.fac) {
                            if (pow_mod_u64(2, e / r, p) == 1 && pow_mod_u64(3, e / r, p) == 1) {
                                bad = true;
                                break;
                            }
                        }
                    }
                }
                if (bad) k_bad++;
            }
            if (k_bad == 0) continue;
            n_bad_orders++;

            i128 w_lo_S = fdiv128((i128)k_bad * odd_w_lo_S[k_odd], e);
            i128 w_hi_S = cdiv128((i128)k_bad * odd_w_hi_S[k_odd], e);
            int ac = a < 3 ? a : 3;
            int bc = b < 2 ? b : 2;
            int ui = bucket_idx(ac, bc);
            int s = (has5 ? 1 : 0) | (has7 ? 2 : 0);

            std::vector<std::tuple<int, i128, i128>> dws;
            gen_div_weights(rec.fac, 0, 1, 1, 1, dws);
            for (const auto& [d, hn, hd] : dws) {
                auto& entry = dmap[d];
                if (!entry.has_bad) {
                    entry.has_bad = true;
                    entry.h_lo_S = fdiv128(hn * B_128, hd);
                    entry.h_hi_S = cdiv128(hn * B_128, hd);
                }
                entry.x_lo[ui][s] += w_lo_S;
                entry.x_hi[ui][s] += w_hi_S;
            }
        }

        // 2. Compute tail_q = tail_odd * f_1d_q(q)
        std::vector<Ball> tail_q(M);
        for (int c = 0; c < M; c++) {
            Ball fq = local_f_1d_q(q, psi[c * M + qmod]);
            tail_q[c] = b_mul(tail_odd[c], fq);
        }

        // Cache tab_base_no57 per odd_primes_no57_items
        std::map<std::vector<std::pair<int, int>>, std::vector<Ball>> odd_no57_tab_cache;
        auto get_odd_no57_tab = [&](const std::vector<std::pair<int, int>>& items_no57) -> const std::vector<Ball>& {
            auto it = odd_no57_tab_cache.find(items_no57);
            if (it == odd_no57_tab_cache.end()) {
                std::vector<int> ps_no57;
                for (const auto& [r, v] : items_no57) ps_no57.push_back(r);
                const auto& tab_s = get_small_excl_no57(ps_no57);
                std::vector<Ball> tab(M);
                for (int c = 0; c < M; c++) tab[c] = b_mul(tab_s[c], tail_q[c]);
                for (const auto& [r, v] : items_no57) {
                    const auto& fv = get_fv(r, v);
                    for (int c = 0; c < M; c++) tab[c] = b_mul(tab[c], fv[c]);
                }
                it = odd_no57_tab_cache.emplace(items_no57, std::move(tab)).first;
            }
            return it->second;
        };

        // 3. For each divisor d in dmap, compute exact (5|e, 7|e) split M_{d, u, s}
        i128 C_rho_lo_S = 0, C_rho_hi_S = 0;
        i128 C_rho_35_lo_S = 0, C_rho_35_hi_S = 0;

        for (const auto& [d, dx] : dmap) {
            auto fac_d = factor_small(d);
            int a_d = 0, b_d = 0, v5 = 0, v7 = 0;
            std::vector<std::pair<int, int>> items_no57;
            for (const auto& [r, pw] : fac_d) {
                if (r == 2) a_d = pw;
                else if (r == 3) b_d = pw;
                else if (r == 5) v5 = pw;
                else if (r == 7) v7 = pw;
                else items_no57.push_back({r, pw});
            }
            const auto& base_no57 = get_odd_no57_tab(items_no57);

            // Build tab_s for s in {0, 1, 2, 3}
            std::vector<Ball> g5_0(M), g5_1(M), g7_0(M), g7_1(M);
            bool has_s[4] = {false, false, false, false};
            if (v5 == 0) {
                g5_0.assign(M, one);
                g5_1 = f5_hit;
            } else {
                g5_0.assign(M, zero);
                g5_1 = get_fv(5, v5);
            }
            if (v7 == 0) {
                g7_0.assign(M, one);
                g7_1 = f7_hit;
            } else {
                g7_0.assign(M, zero);
                g7_1 = get_fv(7, v7);
            }

            std::array<std::vector<Ball>, 4> tab_s;
            for (int s = 0; s < 4; s++) {
                int b5 = s & 1;
                int b7 = (s >> 1) & 1;
                if ((b5 == 0 && v5 > 0) || (b7 == 0 && v7 > 0)) {
                    has_s[s] = false;
                    continue;
                }
                has_s[s] = true;
                tab_s[s].resize(M);
                const auto& f5 = b5 ? g5_1 : g5_0;
                const auto& f7 = b7 ? g7_1 : g7_0;
                for (int c = 0; c < M; c++) {
                    Ball f57 = b_mul(f5[c], f7[c]);
                    tab_s[s][c] = b_mul(base_no57[c], f57);
                }
            }

            // Evaluate M_{d, u, s} in [m_lo, m_hi]
            i128 m_lo[N_BKT][4], m_hi[N_BKT][4];
            for (int ui = 0; ui < N_BKT; ui++) {
                int ac = buckets[ui].first;
                int bc = buckets[ui].second;
                bool skip = (ac < 3 && ac < a_d) || (bc < 2 && bc < b_d);
                if (skip) {
                    for (int s = 0; s < 4; s++) { m_lo[ui][s] = 0; m_hi[ui][s] = 0; }
                    continue;
                }
                const auto& bvec = base_bkt[(a_d * 6 + b_d) * N_BKT + ui];
                for (int s = 0; s < 4; s++) {
                    if (!has_s[s]) {
                        m_lo[ui][s] = 0;
                        m_hi[ui][s] = 0;
                    } else {
                        auto [lo, hi] = dot_re_interval_S(bvec, tab_s[s], M);
                        m_lo[ui][s] = lo;
                        m_hi[ui][s] = hi;
                    }
                }
            }

            // Accumulate C_rho (all s,t) and C_rho_35 ((s|t) == 3)
            i128 sd_lo = 0, sd_hi = 0;
            i128 sd35_lo = 0, sd35_hi = 0;
            for (int u = 0; u < N_BKT; u++) {
                int au = buckets[u].first, bu = buckets[u].second;
                for (int s = 0; s < 4; s++) {
                    i128 x1_lo = dx.x_lo[u][s], x1_hi = dx.x_hi[u][s];
                    i128 m1_lo = m_lo[u][s], m1_hi = m_hi[u][s];
                    if (m1_hi == 0 && x1_hi == 0) continue;
                    for (int v = 0; v < N_BKT; v++) {
                        int av = buckets[v].first, bv = buckets[v].second;
                        int A_uv = au > av ? au : av;
                        int B_uv = bu > bv ? bu : bv;
                        i128 r_lo = rho_lo_S[A_uv][B_uv];
                        i128 r_hi = rho_hi_S[A_uv][B_uv];
                        for (int tt = 0; tt < 4; tt++) {
                            i128 x2_lo = dx.x_lo[v][tt], x2_hi = dx.x_hi[v][tt];
                            if (x1_hi == 0 && x2_hi == 0) continue;
                            i128 m2_lo = m_lo[v][tt], m2_hi = m_hi[v][tt];
                            // Unconditionally valid bounds on x1*m2 + m1*x2 - x1*x2 (all >= 0)
                            i128 p_lo = fdiv128(x1_lo * m2_lo + m1_lo * x2_lo - x1_hi * x2_hi, B_128);
                            i128 p_hi = cdiv128(x1_hi * m2_hi + m1_hi * x2_hi - x1_lo * x2_lo, B_128);
                            if (p_lo < 0) p_lo = 0;
                            i128 term_lo = fdiv128(r_lo * p_lo, B_128);
                            i128 term_hi = cdiv128(r_hi * p_hi, B_128);
                            sd_lo += term_lo;
                            sd_hi += term_hi;
                            if ((s | tt) == 3) {
                                sd35_lo += term_lo;
                                sd35_hi += term_hi;
                            }
                        }
                    }
                }
            }
            C_rho_lo_S += fdiv128(dx.h_lo_S * sd_lo, B_128);
            C_rho_hi_S += cdiv128(dx.h_hi_S * sd_hi, B_128);
            C_rho_35_lo_S += fdiv128(dx.h_lo_S * sd35_lo, B_128);
            C_rho_35_hi_S += cdiv128(dx.h_hi_S * sd35_hi, B_128);
        }

        out << q << " "
            << fmt_128(C_rho_lo_S * S_SCALE_MUL) << " " << fmt_128(C_rho_hi_S * S_SCALE_MUL) << " "
            << fmt_128(C_rho_35_lo_S * S_SCALE_MUL) << " " << fmt_128(C_rho_35_hi_S * S_SCALE_MUL) << " "
            << n_bad_orders << " " << dmap.size() << "\n";

        // Advance tail_odd by f_1d(q, 0) for next prime
        for (int c = 0; c < M; c++) {
            tail_odd[c] = b_mul(tail_odd[c], local_f_1d(q, 0, psi[c * M + qmod]));
        }

        if ((tq + 1) % 100 == 0 || (tq + 1) == n_targ) {
            auto tn = std::chrono::steady_clock::now();
            std::cerr << "  " << (tq + 1) << "/" << n_targ << " primes (q=" << q << ", "
                      << std::chrono::duration_cast<std::chrono::milliseconds>(tn - t1).count() << " ms)\n";
        }
    }

    out.close();
    auto t2 = std::chrono::steady_clock::now();
    std::cerr << "Done in " << std::chrono::duration_cast<std::chrono::milliseconds>(t2 - t0).count()
              << " ms -> " << out_txt << "\n";
    return 0;
}
