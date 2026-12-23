#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using i64 = int64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

// PURE INTEGER __int128 COMPLEX BALL ARITHMETIC — LITERALLY ZERO FLOATS ANYWHERE.
// Internal ball scale: B_CPP = 10^16 (B_CPP^2 = 10^32, > 10^6x headroom inside i128).
// Input/output scale:  S     = 10^24 = B_CPP * SCALE_MUL (SCALE_MUL = 10^8).
static constexpr i64 B_VAL = 10000000000000000LL; // 10^16
static constexpr i128 B_128 = (i128)B_VAL;
static constexpr i128 SCALE_MUL = 100000000LL;    // 10^8
static constexpr i128 S_128 = B_128 * SCALE_MUL;  // 10^24

static inline i128 iabs128(i128 x) { return x < 0 ? -x : x; }

// Floor division for possibly negative numerator, positive denominator.
static inline i128 fdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r < 0) q -= 1;
    return q;
}

// Ceiling division for possibly negative numerator, positive denominator.
static inline i128 cdiv128(i128 a, i128 b) {
    i128 q = a / b;
    i128 r = a % b;
    if (r > 0) q += 1;
    return q;
}

struct Ball {
    i64 r, i, e;
};

struct Ball4 {
    i64 r, i, e, m; // m = |r| + |i|
};

static inline Ball4 pack4(const Ball& z) {
    i64 ar = z.r >= 0 ? z.r : -z.r;
    i64 ai = z.i >= 0 ? z.i : -z.i;
    return Ball4{z.r, z.i, z.e, ar + ai};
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

static inline void mul_vec(const std::vector<Ball>& a, const std::vector<Ball>& b, std::vector<Ball>& out) {
    int n = (int)a.size();
    for (int c = 0; c < n; c++) out[c] = b_mul(a[c], b[c]);
}

// Compute exact certified [lo_B, hi_B] for Re(<bvec, tab>) at scale B_CPP = 10^16.
static inline std::pair<i128, i128> dot_re_interval_B(const std::vector<Ball4>& bvec, const std::vector<Ball>& tab) {
    int M = (int)bvec.size();
    i128 re_sum = 0;
    i128 rad_sum = 0;
    for (int c = 0; c < M; c++) {
        const Ball4& bv = bvec[c];
        const Ball& tv = tab[c];
        i128 tm = iabs128(tv.r) + iabs128(tv.i);
        re_sum += fdiv128((i128)bv.r * tv.r - (i128)bv.i * tv.i, B_128);
        rad_sum += cdiv128((i128)bv.e * tm + (i128)tv.e * bv.m + (i128)bv.e * tv.e, B_128) + 2;
    }
    return {re_sum - rad_sum, re_sum + rad_sum};
}

static inline u128 read_u128(std::ifstream& f) {
    uint64_t lo = 0, hi = 0;
    f.read((char*)&lo, 8);
    f.read((char*)&hi, 8);
    return ((u128)hi << 64) | (u128)lo;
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

// lcm(s, t) == 35 for s, t in {1, 5, 7, 35} mapped to indices {0, 1, 2, 3}.
static constexpr bool IS_PAIR_35[4][4] = {
    {false, false, false, true},  // s=1
    {false, false, true,  true},  // s=5
    {false, true,  false, true},  // s=7
    {true,  true,  true,  true},  // s=35
};

static constexpr int U_A[12] = {0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3};
static constexpr int U_B[12] = {0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2};

struct DivInfo {
    int32_t d, v5, v7, excl_id, f5v_id, f7v_id;
    i128 h_lo_B, h_hi_B;
    std::vector<int32_t> fv_ids;
    std::array<int32_t, 12> bvec_ids;
};

int main(int argc, char** argv) {
    const char* in_bin = argc > 1 ? argv[1] : "w24c01_data.bin";
    const char* out_txt = argc > 2 ? argv[2] : "w24c01_dft_out.txt";
    auto t0 = std::chrono::steady_clock::now();

    std::ifstream f(in_bin, std::ios::binary);
    if (!f) { std::cerr << "Cannot open " << in_bin << "\n"; return 1; }
    int32_t M, n_excl, n_fv, n_bvec, n_div, n_q;
    f.read((char*)&M, 4); f.read((char*)&n_excl, 4);
    f.read((char*)&n_fv, 4); f.read((char*)&n_bvec, 4);
    f.read((char*)&n_div, 4); f.read((char*)&n_q, 4);

    // Read RHO_EXACT[A][B] scaled to B_CPP (directed rounding)
    i128 rho_lo_B[5][3], rho_hi_B[5][3];
    for (int A = 0; A < 5; A++) {
        for (int Bv = 0; Bv < 3; Bv++) {
            i128 r_lo_S = (i128)read_u128(f);
            i128 r_hi_S = (i128)read_u128(f);
            rho_lo_B[A][Bv] = fdiv128(r_lo_S, SCALE_MUL);
            rho_hi_B[A][Bv] = cdiv128(r_hi_S, SCALE_MUL);
        }
    }

    auto read_vec = [&](std::vector<Ball>& v) {
        v.resize(M);
        f.read((char*)v.data(), M * sizeof(Ball));
    };

    std::vector<Ball> f5_hit, f7_hit, tail_odd;
    read_vec(f5_hit);
    read_vec(f7_hit);
    read_vec(tail_odd);

    std::vector<std::vector<Ball>> excl_list(n_excl), fv_list(n_fv);
    for (int i = 0; i < n_excl; i++) read_vec(excl_list[i]);
    for (int i = 0; i < n_fv; i++) read_vec(fv_list[i]);

    std::vector<std::vector<Ball4>> bvec_list(n_bvec);
    std::vector<Ball> tmp_b(M);
    for (int i = 0; i < n_bvec; i++) {
        f.read((char*)tmp_b.data(), M * sizeof(Ball));
        bvec_list[i].resize(M);
        for (int c = 0; c < M; c++) bvec_list[i][c] = pack4(tmp_b[c]);
    }

    std::vector<DivInfo> divs(n_div);
    for (int i = 0; i < n_div; i++) {
        DivInfo& di = divs[i];
        f.read((char*)&di.d, 4);
        f.read((char*)&di.v5, 4);
        f.read((char*)&di.v7, 4);
        f.read((char*)&di.excl_id, 4);
        f.read((char*)&di.f5v_id, 4);
        f.read((char*)&di.f7v_id, 4);
        i128 h_lo_S = (i128)read_u128(f);
        i128 h_hi_S = (i128)read_u128(f);
        di.h_lo_B = fdiv128(h_lo_S, SCALE_MUL);
        di.h_hi_B = cdiv128(h_hi_S, SCALE_MUL);
        int32_t nfv = 0;
        f.read((char*)&nfv, 4);
        di.fv_ids.resize(nfv);
        for (int j = 0; j < nfv; j++) f.read((char*)&di.fv_ids[j], 4);
        for (int u = 0; u < 12; u++) f.read((char*)&di.bvec_ids[u], 4);
    }

    std::ofstream out(out_txt);
    out << "# q repro_w19_lo_S corr_all_sym_hi_S corr_35_sym_hi_S corr_35_w19_hi_S n_d\n";

    std::vector<Ball> fq(M), f0q(M), tail_q(M), tab_b(M);
    std::vector<Ball> tab_s[4];
    for (int s = 0; s < 4; s++) tab_s[s].resize(M);
    std::vector<Ball> tmp_mul(M);

    // Per-divisor cache for current q (reset each q):
    // base_id = (excl_id, fv_ids) -> not even needed, just cache by did? No, each did appears <= 1 per q!
    // Even better: cache tab_b by key (excl_id, fv_ids) — identical for all (a_d, b_d, v5, v7)!
    // Simply key by string? Small integer vector! Actually with 480 primes * 500 divs in C++, direct compute is < 2s!
    i64 total_bad_gt_mass = 0;

    for (int qi = 0; qi < n_q; qi++) {
        int32_t q = 0, n_qd = 0;
        f.read((char*)&q, 4);
        f.read((char*)&n_qd, 4);
        f.read((char*)fq.data(), M * sizeof(Ball));
        f.read((char*)f0q.data(), M * sizeof(Ball));
        mul_vec(tail_odd, fq, tail_q);

        i128 corr_repro_lo_B = 0;
        i128 corr_all_sym_hi_B = 0;
        i128 corr_35_sym_hi_B = 0;
        i128 corr_35_w19_hi_B = 0;

        for (int k = 0; k < n_qd; k++) {
            int32_t did = 0, n_ent = 0;
            f.read((char*)&did, 4);
            f.read((char*)&n_ent, 4);
            const DivInfo& di = divs[did];

            // Load bad-head weights x_lo_B[u][s], x_hi_B[u][s]
            i128 x_lo[12][4] = {};
            i128 x_hi[12][4] = {};
            i128 x_u_lo[12] = {};
            bool u_has_bad[12] = {};
            for (int e = 0; e < n_ent; e++) {
                uint8_t ui = 0, si = 0;
                f.read((char*)&ui, 1);
                f.read((char*)&si, 1);
                i128 vlo_S = (i128)read_u128(f);
                i128 vhi_S = (i128)read_u128(f);
                i128 vlo_B = fdiv128(vlo_S, SCALE_MUL);
                i128 vhi_B = cdiv128(vhi_S, SCALE_MUL);
                x_lo[ui][si] += vlo_B;
                x_hi[ui][si] += vhi_B;
                x_u_lo[ui] += vlo_B;
                if (vhi_B > 0) u_has_bad[ui] = true;
            }

            // Build base table tab_b = excl[di.excl_id] * tail_q * prod(fv_list[fid])
            mul_vec(excl_list[di.excl_id], tail_q, tab_b);
            for (int fid : di.fv_ids) {
                mul_vec(tab_b, fv_list[fid], tmp_mul);
                tab_b.swap(tmp_mul);
            }

            // Build split tables for s in {0:1, 1:5, 2:7, 3:35}
            bool s_active[4] = {false, false, false, false};
            if (di.v5 == 0 && di.v7 == 0) {
                s_active[0] = s_active[1] = s_active[2] = s_active[3] = true;
                tab_s[0] = tab_b;
                mul_vec(tab_b, f5_hit, tab_s[1]);
                mul_vec(tab_b, f7_hit, tab_s[2]);
                mul_vec(tab_s[1], f7_hit, tab_s[3]);
            } else if (di.v5 > 0 && di.v7 == 0) {
                s_active[1] = s_active[3] = true;
                mul_vec(tab_b, fv_list[di.f5v_id], tab_s[1]);
                mul_vec(tab_s[1], f7_hit, tab_s[3]);
            } else if (di.v5 == 0 && di.v7 > 0) {
                s_active[2] = s_active[3] = true;
                mul_vec(tab_b, fv_list[di.f7v_id], tab_s[2]);
                mul_vec(tab_s[2], f5_hit, tab_s[3]);
            } else {
                s_active[3] = true;
                mul_vec(tab_b, fv_list[di.f5v_id], tmp_mul);
                mul_vec(tmp_mul, fv_list[di.f7v_id], tab_s[3]);
            }

            // Evaluate 1D DFT split masses m_lo[u][s], m_hi[u][s]
            i128 m_lo[12][4] = {};
            i128 m_hi[12][4] = {};
            i128 m_u_lo[12] = {};
            bool u_active[12] = {};
            for (int u = 0; u < 12; u++) {
                int bid = di.bvec_ids[u];
                if (bid < 0) continue;
                const auto& bv = bvec_list[bid];
                for (int s = 0; s < 4; s++) {
                    if (!s_active[s]) continue;
                    auto [vlo, vhi] = dot_re_interval_B(bv, tab_s[s]);
                    if (vhi > 0) { m_hi[u][s] = vhi; u_active[u] = true; }
                    if (vlo > 0) { m_lo[u][s] = vlo; m_u_lo[u] += vlo; }
                }
                if (u_has_bad[u]) {
                    u_active[u] = true;
                    for (int s = 0; s < 4; s++) {
                        if (x_hi[u][s] > m_hi[u][s]) {
                            total_bad_gt_mass++;
                            std::cerr << "ERROR q=" << q << " d=" << di.d << " u=" << u << " s=" << s
                                      << " x_hi=" << fmt_128(x_hi[u][s]) << " > m_hi=" << fmt_128(m_hi[u][s]) << "\n";
                            return 1;
                        }
                    }
                }
            }

            // 1) Repro W19A-04 lower bound (exact W19A-04 loop)
            i128 s_repro_lo = 0;
            for (int u = 0; u < 12; u++) {
                if (x_u_lo[u] == 0) continue;
                i128 xu = x_u_lo[u], mu = m_u_lo[u];
                for (int v = 0; v < 12; v++) {
                    if (m_u_lo[v] == 0) continue;
                    i128 xv = x_u_lo[v], mv = m_u_lo[v];
                    i128 pw = fdiv128(xu * mv + mu * xv - xu * xv, B_128);
                    int A_uv = std::max(U_A[u], U_A[v]);
                    int B_uv = std::max(U_B[u], U_B[v]);
                    s_repro_lo += fdiv128(rho_lo_B[A_uv][B_uv] * pw, B_128);
                }
            }
            corr_repro_lo_B += fdiv128(di.h_lo_B * s_repro_lo, B_128);

            // 2) Rigorous upper bounds on ALL pairs and on 35|e1*e2 pairs (symmetric)
            i128 s_all_sym_hi = 0;
            i128 s_35_sym_hi = 0;
            i128 s_35_w19_hi = 0;
            for (int u = 0; u < 12; u++) {
                if (!u_active[u]) continue;
                for (int v = 0; v < 12; v++) {
                    if (!u_active[v]) continue;
                    if (!u_has_bad[u] && !u_has_bad[v]) continue;
                    int A_uv = std::max(U_A[u], U_A[v]);
                    int B_uv = std::max(U_B[u], U_B[v]);
                    i128 r_hi = rho_hi_B[A_uv][B_uv];
                    i128 p_all = 0, p_35 = 0, p_35_w19 = 0;
                    for (int s = 0; s < 4; s++) {
                        i128 x1 = x_hi[u][s];
                        i128 m1 = m_hi[u][s];
                        for (int t = 0; t < 4; t++) {
                            i128 x2 = x_hi[v][t];
                            if (x1 == 0 && x2 == 0) continue;
                            i128 m2 = m_hi[v][t];
                            i128 pw = cdiv128(x1 * m2 + m1 * x2 - x1 * x2, B_128);
                            p_all += pw;
                            if (IS_PAIR_35[s][t]) {
                                p_35 += pw;
                                if (u_has_bad[u]) p_35_w19 += pw;
                            }
                        }
                    }
                    if (p_all > 0) s_all_sym_hi += cdiv128(r_hi * p_all, B_128);
                    if (p_35 > 0) s_35_sym_hi += cdiv128(r_hi * p_35, B_128);
                    if (p_35_w19 > 0) s_35_w19_hi += cdiv128(r_hi * p_35_w19, B_128);
                }
            }
            corr_all_sym_hi_B += cdiv128(di.h_hi_B * s_all_sym_hi, B_128);
            corr_35_sym_hi_B += cdiv128(di.h_hi_B * s_35_sym_hi, B_128);
            corr_35_w19_hi_B += cdiv128(di.h_hi_B * s_35_w19_hi, B_128);
        }

        // Convert back to S = 10^24 with exact outward rounding
        out << q << " "
            << fmt_128(corr_repro_lo_B * SCALE_MUL) << " "
            << fmt_128(corr_all_sym_hi_B * SCALE_MUL) << " "
            << fmt_128(corr_35_sym_hi_B * SCALE_MUL) << " "
            << fmt_128(corr_35_w19_hi_B * SCALE_MUL) << " "
            << n_qd << "\n";

        // Advance tail_odd by f0q
        mul_vec(tail_odd, f0q, tmp_mul);
        tail_odd.swap(tmp_mul);

        if ((qi + 1) % 80 == 0 || (qi + 1) == n_q) {
            auto tn = std::chrono::steady_clock::now();
            std::cerr << "  " << (qi + 1) << "/" << n_q << " primes (last q=" << q << ", "
                      << std::chrono::duration<double>(tn - t0).count() << "s)\n";
        }
    }
    out.close();
    auto t1 = std::chrono::steady_clock::now();
    std::cerr << "Done all " << n_q << " primes in " << std::chrono::duration<double>(t1 - t0).count()
              << "s | bad_gt_mass=" << total_bad_gt_mass << "\n";
    return 0;
}
