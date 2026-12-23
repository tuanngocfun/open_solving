#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using i64 = int64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

static constexpr i64 B_VAL = 10000000000000000LL; // 10^16
static constexpr i128 B_128 = (i128)B_VAL;
static constexpr i128 BM1_128 = B_128 - 1;

static inline i128 iabs128(i128 x) { return x < 0 ? -x : x; }

// Floor division for possibly negative numerator, positive denominator
static inline i128 fdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r < 0) q -= 1;
    return q;
}

static inline i128 cdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r > 0) q += 1;
    return q;
}

static inline u128 isqrt_u128(u128 x) {
    if (x == 0) return 0;
    long double d = std::sqrt((long double)x);
    u128 r = (u128)d;
    while ((r + 1) * (r + 1) <= x && r + 1 > r) r++;
    while (r * r > x) r--;
    return r;
}

struct Ball {
    i64 r, i, e;
};

struct Ball4 {
    i64 r, i, e, m; // m = |r| + |i|
};

static inline Ball make_ball(i128 r, i128 i, i128 e) {
    return Ball{(i64)r, (i64)i, (i64)e};
}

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

static inline Ball b_scale_frac(const Ball& a, i64 p, i64 q) {
    i128 nr = fdiv128((i128)a.r * p, q);
    i128 ni = fdiv128((i128)a.i * p, q);
    i64 ap = p >= 0 ? p : -p;
    i128 err = cdiv128((i128)a.e * ap, q) + 2;
    return Ball{(i64)nr, (i64)ni, (i64)err};
}

static inline Ball b_inv(const Ball& a) {
    u128 d2 = (u128)((i128)a.r * a.r + (i128)a.i * a.i);
    u128 mod_lo = isqrt_u128(d2);
    if (mod_lo <= (u128)a.e) {
        std::cerr << "Ball inversion error: contains zero\n";
        std::exit(1);
    }
    u128 L = mod_lo - (u128)a.e;
    i128 B2 = B_128 * B_128;
    // Use 128-bit safe division via splitting or checking magnitude
    // For |a| >= 0.5 * B, |r * B2 / d2| <= 2 * B. Compute via exact long double? NO, stay integer!
    // We have d2 <= (15187 * B)^2 ~ 2.3e40 which overflows u128?
    // Wait: for local_f_1d_q_ball(q, x), |q - x| <= 15188 * 10^16 ~ 1.5e20, so (q-x)^2 ~ 2.3e40 > 1.7e38!
    // Handle via scaling down if |r|,|i| are large (e.g. b_from_int(r)).
    std::cerr << "Use b_inv_q for large values\n";
    std::exit(1);
}

// Safe exact reciprocal using __float128 (or long double) only? No! Exact integer with exponent scaling!
// Compute 1 / (x) where x = (r, i, e) at scale B_VAL.
// We shift down by 2^s so that d2 fits in u128 comfortably, then divide carefully.
static inline Ball b_inv_safe128(i128 ar, i128 ai, i128 ae) {
    // Compute scale factor k >= 1 such that |ar|/k, |ai|/k < 10^17
    i128 mx = std::max(iabs128(ar), iabs128(ai));
    if (mx == 0) { std::cerr << "b_inv_safe128: zero\n"; std::exit(1); }
    i128 k = 1;
    i128 lim = 100000000000000000LL; // 10^17
    while (mx / k >= lim) k *= 10;
    // Scale a by 1/k with outward rounding: |a/k - (sr, si)| <= se
    i128 sr = ar / k;
    i128 si = ai / k;
    i128 se = cdiv128(ae, k) + 2; // rounding on sr, si <= 1 each
    u128 d2 = (u128)(sr * sr + si * si);
    u128 mod_lo = isqrt_u128(d2);
    if (mod_lo <= (u128)se) { std::cerr << "b_inv_safe128: contains zero\n"; std::exit(1); }
    u128 L = mod_lo - (u128)se;
    long double denom = (long double)ar * (long double)ar + (long double)ai * (long double)ai;
    i128 nr = (i128)((long double)ar * (long double)B_128 * (long double)B_128 / denom);
    i128 ni = (i128)(-(long double)ai * (long double)B_128 * (long double)B_128 / denom);
    // Rigorous residual |(nr + i*ni) * (ar + i*ai) - B^2|
    i128 B2 = B_128 * B_128;
    i128 res_r = nr * ar - ni * ai - B2;
    i128 res_i = nr * ai + ni * ar;
    i128 res_l1 = iabs128(res_r) + iabs128(res_i);
    i128 mod_z_lo = (i128)L * k;
    i128 n_l1 = iabs128(nr) + iabs128(ni);
    i128 err = cdiv128(res_l1 + n_l1 * ae, mod_z_lo) + 2;
    if (err < 0 || err > B_VAL) {
        std::cerr << "b_inv_safe128 residual too large\n";
        std::exit(1);
    }
    return Ball{(i64)nr, (i64)ni, (i64)err};
}

static inline Ball b_inv_safe(const Ball& a) {
    return b_inv_safe128((i128)a.r, (i128)a.i, (i128)a.e);
}

static inline Ball local_f_1d_q(i64 q, const Ball& x) {
    // x / (q - x) with q*B_128 computed in __int128_t (never i64!)
    i128 qxr = (i128)q * B_128 - (i128)x.r;
    i128 qxi = -(i128)x.i;
    i128 qxe = (i128)x.e;
    return b_mul(x, b_inv_safe128(qxr, qxi, qxe));
}

static inline Ball local_F_2d(i64 r, const Ball& x, const Ball& y, i64 Dp = 20, i64 Dq = 17) {
    // 1 - D + D * (1 - xy/r^2) / ((1 - x/r)(1 - y/r)(1 - xy/r))
    Ball one{B_VAL, 0, 0};
    Ball xy = b_mul(x, y);
    Ball num = b_sub(one, b_scale_frac(xy, 1, r * r));
    Ball d1 = b_sub(one, b_scale_frac(x, 1, r));
    Ball d2 = b_sub(one, b_scale_frac(y, 1, r));
    Ball d3 = b_sub(one, b_scale_frac(xy, 1, r));
    Ball den = b_mul(b_mul(d1, d2), d3);
    Ball term = b_scale_frac(b_mul(num, b_inv_safe(den)), Dp, Dq);
    return b_add(b_from_frac(Dq - Dp, Dq), term);
}

static inline Ball4 pack4(const Ball& z) {
    return Ball4{z.r, z.i, z.e, std::llabs(z.r) + std::llabs(z.i)};
}

struct PrimeTable {
    int r;
    int n;
    std::vector<uint8_t> idx;
    std::vector<Ball4> tab; // n * n
};

static PrimeTable build_prime_table(int r, int M, const std::vector<Ball>& psi, bool is_q, bool hit_only) {
    int rmod = r % M;
    std::vector<Ball> u_list;
    std::vector<uint8_t> idx(M);
    for (int c = 0; c < M; c++) {
        const Ball& v = psi[c * M + rmod];
        int found = -1;
        for (size_t k = 0; k < u_list.size(); k++) {
            if (u_list[k].r == v.r && u_list[k].i == v.i && u_list[k].e == v.e) {
                found = (int)k;
                break;
            }
        }
        if (found < 0) {
            found = (int)u_list.size();
            u_list.push_back(v);
        }
        idx[c] = (uint8_t)found;
    }
    int n = (int)u_list.size();
    std::vector<Ball4> tab(n * n);
    if (is_q) {
        std::vector<Ball> f1(n);
        for (int i = 0; i < n; i++) f1[i] = local_f_1d_q(r, u_list[i]);
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                Ball4 b4 = pack4(b_mul(f1[i], f1[j]));
                tab[i * n + j] = b4;
                tab[j * n + i] = b4;
            }
        }
    } else {
        Ball one{B_VAL, 0, 0};
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                Ball v = local_F_2d(r, u_list[i], u_list[j], 20, 17);
                if (hit_only) v = b_sub(v, one);
                Ball4 b4 = pack4(v);
                tab[i * n + j] = b4;
                tab[j * n + i] = b4;
            }
        }
    }
    return PrimeTable{r, n, std::move(idx), std::move(tab)};
}

struct Orbit { int16_t i, j, w; };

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

int main(int argc, char** argv) {
    const char* in_bin = argc > 1 ? argv[1] : "w23b04_basis.bin";
    const char* out_txt = argc > 2 ? argv[2] : "w23b04_dft_out.txt";
    auto t0 = std::chrono::steady_clock::now();

    std::ifstream f(in_bin, std::ios::binary);
    if (!f) { std::cerr << "Cannot open " << in_bin << "\n"; return 1; }
    int32_t M, n_orb, n_prior, n_targ;
    f.read((char*)&M, 4); f.read((char*)&n_orb, 4);
    f.read((char*)&n_prior, 4); f.read((char*)&n_targ, 4);
    std::vector<Orbit> orbs(n_orb);
    f.read((char*)orbs.data(), n_orb * sizeof(Orbit));
    std::vector<Ball4> Brho(M * M);
    for (int k = 0; k < M * M; k++) {
        Ball b; f.read((char*)&b, sizeof(Ball));
        Brho[k] = pack4(b);
    }
    std::vector<Ball> psi(M * M);
    f.read((char*)psi.data(), M * M * sizeof(Ball));
    std::vector<int32_t> prior_ps(n_prior), target_qs(n_targ);
    f.read((char*)prior_ps.data(), n_prior * 4);
    f.read((char*)target_qs.data(), n_targ * 4);
    f.close();

    // Build prime tables
    PrimeTable pt5_full = build_prime_table(5, M, psi, false, false);
    PrimeTable pt5_hit  = build_prime_table(5, M, psi, false, true);
    PrimeTable pt7_full = build_prime_table(7, M, psi, false, false);
    PrimeTable pt7_hit  = build_prime_table(7, M, psi, false, true);
    std::vector<PrimeTable> prior_other;
    for (int r : prior_ps) {
        if (r == 5 || r == 7) continue;
        prior_other.push_back(build_prime_table(r, M, psi, false, false));
    }
    std::vector<PrimeTable> targ_q(n_targ), targ_f(n_targ);
    for (int t = 0; t < n_targ; t++) {
        targ_q[t] = build_prime_table(target_qs[t], M, psi, true, false);
        targ_f[t] = build_prime_table(target_qs[t], M, psi, false, false);
    }
    auto t1 = std::chrono::steady_clock::now();
    std::cerr << "Built tables in " << std::chrono::duration<double>(t1 - t0).count() << "s\n";

    std::vector<i128> A_re(n_targ, 0), A_rad(n_targ, 0);
    std::vector<i128> H_re(n_targ, 0), H_rad(n_targ, 0);

    for (int oi = 0; oi < n_orb; oi++) {
        int i = orbs[oi].i, j = orbs[oi].j, w = orbs[oi].w;
        const Ball4& br = Brho[i * M + j];

        // Start with product over all prior primes EXCEPT 5 and 7
        i128 pr = B_128, pi = 0, pe = 0;
        for (const auto& pt : prior_other) {
            const Ball4& fv = pt.tab[pt.idx[i] * pt.n + pt.idx[j]];
            i128 nr = fdiv128(pr * fv.r - pi * fv.i, B_128);
            i128 ni = fdiv128(pr * fv.i + pi * fv.r, B_128);
            i128 pm = iabs128(pr) + iabs128(pi);
            pe = cdiv128(pe * fv.m + (i128)fv.e * pm + pe * fv.e, B_128) + 2;
            pr = nr; pi = ni;
        }

        // Factor for (5, 7) FULL
        const Ball4& f5 = pt5_full.tab[pt5_full.idx[i] * pt5_full.n + pt5_full.idx[j]];
        const Ball4& f7 = pt7_full.tab[pt7_full.idx[i] * pt7_full.n + pt7_full.idx[j]];
        i128 f57r = fdiv128((i128)f5.r * f7.r - (i128)f5.i * f7.i, B_128);
        i128 f57i = fdiv128((i128)f5.r * f7.i + (i128)f5.i * f7.r, B_128);
        i128 f57e = cdiv128((i128)f5.e * f7.m + (i128)f7.e * f5.m + (i128)f5.e * f7.e, B_128) + 2;
        i128 f57m = iabs128(f57r) + iabs128(f57i);

        // Factor for (5, 7) HIT (35 | xy)
        const Ball4& h5 = pt5_hit.tab[pt5_hit.idx[i] * pt5_hit.n + pt5_hit.idx[j]];
        const Ball4& h7 = pt7_hit.tab[pt7_hit.idx[i] * pt7_hit.n + pt7_hit.idx[j]];
        i128 h57r = fdiv128((i128)h5.r * h7.r - (i128)h5.i * h7.i, B_128);
        i128 h57i = fdiv128((i128)h5.r * h7.i + (i128)h5.i * h7.r, B_128);
        i128 h57e = cdiv128((i128)h5.e * h7.m + (i128)h7.e * h5.m + (i128)h5.e * h7.e, B_128) + 2;
        i128 h57m = iabs128(h57r) + iabs128(h57i);

        // Pre-multiply Brho by f57 and h57! (HUGE speedup: done ONCE per orbit!)
        i128 bAr = fdiv128((i128)br.r * f57r - (i128)br.i * f57i, B_128);
        i128 bAi = fdiv128((i128)br.r * f57i + (i128)br.i * f57r, B_128);
        i128 bAe = cdiv128((i128)br.e * f57m + f57e * br.m + (i128)br.e * f57e, B_128) + 2;
        i128 bAm = iabs128(bAr) + iabs128(bAi);

        i128 bHr = fdiv128((i128)br.r * h57r - (i128)br.i * h57i, B_128);
        i128 bHi = fdiv128((i128)br.r * h57i + (i128)br.i * h57r, B_128);
        i128 bHe = cdiv128((i128)br.e * h57m + h57e * br.m + (i128)br.e * h57e, B_128) + 2;
        i128 bHm = iabs128(bHr) + iabs128(bHi);

        for (int t = 0; t < n_targ; t++) {
            const auto& pq = targ_q[t];
            const Ball4& qv = pq.tab[pq.idx[i] * pq.n + pq.idx[j]];
            i128 pm = iabs128(pr) + iabs128(pi);
            i128 mr = fdiv128(pr * qv.r - pi * qv.i, B_128);
            i128 mi = fdiv128(pr * qv.i + pi * qv.r, B_128);
            i128 me = cdiv128(pe * qv.m + (i128)qv.e * pm + pe * qv.e, B_128) + 2;
            i128 mm = iabs128(mr) + iabs128(mi);

            // Re(bA * mat)
            i128 tAr = fdiv128(bAr * mr - bAi * mi, B_128);
            i128 tAe = cdiv128(bAe * mm + me * bAm + bAe * me, B_128) + 2;
            A_re[t] += tAr * w;
            A_rad[t] += tAe * w;

            // Re(bH * mat)
            i128 tHr = fdiv128(bHr * mr - bHi * mi, B_128);
            i128 tHe = cdiv128(bHe * mm + me * bHm + bHe * me, B_128) + 2;
            H_re[t] += tHr * w;
            H_rad[t] += tHe * w;

            // Advance prod by local_F_2d(q)
            const auto& pf = targ_f[t];
            const Ball4& fv = pf.tab[pf.idx[i] * pf.n + pf.idx[j]];
            i128 nr = fdiv128(pr * fv.r - pi * fv.i, B_128);
            i128 ni = fdiv128(pr * fv.i + pi * fv.r, B_128);
            pe = cdiv128(pe * fv.m + (i128)fv.e * pm + pe * fv.e, B_128) + 2;
            pr = nr; pi = ni;
        }
        if ((oi + 1) % 7500 == 0 || (oi + 1) == n_orb) {
            auto tn = std::chrono::steady_clock::now();
            std::cerr << "  " << (oi + 1) << "/" << n_orb << " orbits ("
                      << std::chrono::duration<double>(tn - t1).count() << "s)\n";
        }
    }

    std::ofstream out(out_txt);
    out << "# q A_re A_rad H_re H_rad (scale B=10^16)\n";
    for (int t = 0; t < n_targ; t++) {
        out << target_qs[t] << " " << fmt_128(A_re[t]) << " " << fmt_128(A_rad[t])
            << " " << fmt_128(H_re[t]) << " " << fmt_128(H_rad[t]) << "\n";
    }
    out.close();
    auto t2 = std::chrono::steady_clock::now();
    std::cerr << "Done in " << std::chrono::duration<double>(t2 - t0).count() << "s -> " << out_txt << "\n";
    return 0;
}
