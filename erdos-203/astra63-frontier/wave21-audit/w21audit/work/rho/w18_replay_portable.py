#!/usr/bin/env python3
"""Wave 18A-08 Task 1: Independent exact-integer 248,832-orbit B0b rho_table.json replay.

Compiles a standalone C++17 OpenMP kernel (zero floats, zero bare asserts, exact __int128
cross-multiplication) that exhaustively sweeps ALL 248,832 canonical translation orbits
of B0b on (Z/144Z)^2 across ALL 511 2-adic x 121 3-adic affine cosets.

Also independently verifies every winning witness in pure Python directly against
base_verify.grid(p), computes C_eff_coupled in exact fractions.Fraction arithmetic,
and checks 100% exact equality against rho_table.json.
"""
from fractions import Fraction as F
import ctypes
import hashlib
import json
import os
import subprocess
import sys
import time
from math import prod

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
RHO_TABLE_JSON = os.path.abspath(os.path.join(OUT_DIR,"../../../w17audit/deliver/rho_table.json"))
BASE_VERIFY_DIR = os.path.abspath(os.path.join(OUT_DIR,"../../../w14audit"))
sys.path.insert(0, BASE_VERIFY_DIR)
from base_verify import P, M, grid, closure, exponent_bucket_kernel

EXPECTED_C_EFF = F(11770945995591419762, 420616723037386655)
EXPECTED_MAX_RHO = F(756, 383)
EXPECTED_D0 = F(5184, 2257)
EXPECTED_ORBITS = 248832
EXPECTED_MIN_SURV = 9028


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def build_crt_map():
    crt_to_idx = [0] * (256 * 81)
    for k in range(M):
        k2, k3 = k % 16, k % 9
        for l in range(M):
            l2, l3 = l % 16, l % 9
            crt_to_idx[(k2 * 16 + l2) * 81 + (k3 * 9 + l3)] = k * M + l
    return crt_to_idx


def prim_dirs(prime, exp):
    if exp == 0:
        return [(0, 0)]
    mod = prime ** exp
    return [(1, v) for v in range(mod)] + [(u, 1) for u in range(0, mod, prime)]


def build_cosets():
    d2_meta = []
    l2_pts = []
    for A in range(5):
        mod2 = 2 ** A
        for d2 in prim_dirs(2, A):
            d2_meta.append((A, d2))
            for c2 in range(mod2):
                pts = [
                    k2 * 16 + l2
                    for k2 in range(16)
                    for l2 in range(16)
                    if mod2 == 1 or (d2[0] * k2 + d2[1] * l2) % mod2 == c2
                ]
                l2_pts.append(pts)

    d3_meta = []
    l3_pts = []
    for B in range(3):
        mod3 = 3 ** B
        for d3 in prim_dirs(3, B):
            d3_meta.append((B, d3))
            for c3 in range(mod3):
                pts = [
                    k3 * 9 + l3
                    for k3 in range(9)
                    for l3 in range(9)
                    if mod3 == 1 or (d3[0] * k3 + d3[1] * l3) % mod3 == c3
                ]
                l3_pts.append(pts)

    check(len(d2_meta) == 46 and len(l2_pts) == 511, "2-adic coset count mismatch")
    check(len(d3_meta) == 17 and len(l3_pts) == 121, "3-adic coset count mismatch")
    return d2_meta, l2_pts, d3_meta, l3_pts


def build_orbits_crt():
    crt_to_idx = build_crt_map()
    G = {p: grid(p) for p in P}
    G_crt = {p: tuple(G[p][idx] for idx in crt_to_idx) for p in P}
    H = list(range(M * M))
    R = []
    sizes = []
    masks_crt = []
    for p in P:
        g = closure(p)
        subgroup = {G_crt[p][i] for i in H}
        remaining = set(g)
        reps = []
        while remaining:
            t = min(remaining)
            coset = {t * x % p for x in subgroup}
            check(coset <= remaining, "invalid coset partition")
            remaining -= coset
            reps.append(t)
        sizes.append(len(subgroup))
        R.append(reps)
        H = [i for i in H if G_crt[p][i] == 1]

        p_masks = []
        row_crt = G_crt[p]
        for t in reps:
            lo = [0] * 256
            hi = [0] * 256
            for i2 in range(256):
                base = i2 * 81
                m_lo = 0
                for i3 in range(64):
                    if row_crt[base + i3] == t:
                        m_lo |= 1 << i3
                m_hi = 0
                for i3 in range(64, 81):
                    if row_crt[base + i3] == t:
                        m_hi |= 1 << (i3 - 64)
                lo[i2] = m_lo
                hi[i2] = m_hi
            p_masks.append((lo, hi))
        masks_crt.append(p_masks)

    n_orbits = prod(len(r) for r in R)
    check(n_orbits == EXPECTED_ORBITS and len(H) == 1, f"unexpected orbits={n_orbits}, stab={len(H)}")
    return R, masks_crt, G_crt


CPP_SOURCE = r"""
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <omp.h>

static constexpr int NP = 8;
static constexpr int N2 = 256;
static constexpr int NTOT = 20736;
static constexpr uint64_t FULL_HI = (1ULL << 17) - 1ULL;
static constexpr int ND2 = 46;
static constexpr int ND3 = 17;
static constexpr int NC2 = 511;

static int g_n_reps[NP];
static const uint64_t *g_m_lo[NP];
static const uint64_t *g_m_hi[NP];

static uint64_t g_b2_lo[12][9];
static uint64_t g_b2_hi[12][9];
static int g_b1_src_dir[4];
static int g_b1_src_c[4][3][3];
static uint8_t g_a4_pts[24][16][16];

static int g_a_parent_child_dir[ND2];
static int g_a_c2_step[ND2];
static int g_a_dir_A[ND2];
static int g_a_dir_nC[ND2];
static int g_a_dir_off[ND2];
static int g_b_dir_B[ND3];
static int g_b_dir_nC[ND3];

static int64_t g_alpha_num[5][3];
static int64_t g_alpha_den[5][3];

struct BucketBest {
    int64_t num[5][3];
    int64_t den[5][3];
    int info[5][3][3]; // di, dj, hit
    int c[5][3][2];    // c2, c3
    int rep[5][3][NP];
    uint64_t seen;
    uint64_t evaluated;
    int min_surv;
    int worst_rep[NP];

    void init_empty() {
        for (int A = 0; A < 5; A++) {
            for (int B = 0; B < 3; B++) {
                num[A][B] = (A == 0 && B == 0) ? 1 : -1;
                den[A][B] = 1;
                info[A][B][0] = info[A][B][1] = info[A][B][2] = 0;
                c[A][B][0] = c[A][B][1] = 0;
                for (int k = 0; k < NP; k++) rep[A][B][k] = 0;
            }
        }
        seen = 0;
        evaluated = 0;
        min_surv = NTOT + 1;
        for (int k = 0; k < NP; k++) worst_rep[k] = 0;
    }

    void merge_from(const BucketBest &o) {
        for (int A = 0; A < 5; A++) {
            for (int B = 0; B < 3; B++) {
                if (A == 0 && B == 0) continue;
                if (o.num[A][B] < 0) continue;
                if (num[A][B] < 0 ||
                    (__int128)o.num[A][B] * (__int128)den[A][B] >
                    (__int128)num[A][B] * (__int128)o.den[A][B]) {
                    num[A][B] = o.num[A][B];
                    den[A][B] = o.den[A][B];
                    for (int t = 0; t < 3; t++) info[A][B][t] = o.info[A][B][t];
                    c[A][B][0] = o.c[A][B][0];
                    c[A][B][1] = o.c[A][B][1];
                    for (int k = 0; k < NP; k++) rep[A][B][k] = o.rep[A][B][k];
                }
            }
        }
        seen += o.seen;
        evaluated += o.evaluated;
        if (o.min_surv < min_surv) {
            min_surv = o.min_surv;
            for (int k = 0; k < NP; k++) worst_rep[k] = o.worst_rep[k];
        }
    }
};

static inline void eval_orbit(
    const uint64_t *s_lo,
    const uint64_t *s_hi,
    int s_cnt,
    const int *cur_rep,
    int mode_pass,
    const int64_t ref_num[5][3],
    const int64_t ref_den[5][3],
    BucketBest &local_best
) {
    int need_B[3] = {0, 0, 0};
    int need_AB[5][3];
    int any_need = 0;
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            if (A == 0 && B == 0) {
                need_AB[A][B] = 0;
                continue;
            }
            if (mode_pass == 1) {
                need_AB[A][B] = 1;
            } else {
                // Compare against the strictly tighter of global warm-start ref_best and thread local_best
                int64_t bn = local_best.num[A][B];
                int64_t bd = local_best.den[A][B];
                if (bn < 0 || (ref_num[A][B] >= 0 && (__int128)ref_num[A][B] * bd > (__int128)bn * ref_den[A][B])) {
                    bn = ref_num[A][B];
                    bd = ref_den[A][B];
                }
                __int128 lhs = (__int128)g_alpha_num[A][B] * 20736 * (__int128)bd;
                __int128 rhs = (__int128)bn * (__int128)g_alpha_den[A][B] * (__int128)s_cnt;
                need_AB[A][B] = (lhs > rhs) ? 1 : 0;
            }
            if (need_AB[A][B]) {
                need_B[B] = 1;
                any_need = 1;
            }
        }
    }
    if (!any_need) return;
    local_best.evaluated++;

    uint16_t c3_b2[12][9][N2];
    uint16_t c3_b1[4][3][N2];
    uint16_t c3_b0[N2];

    if (need_B[2] || need_B[1]) {
        for (int d = 0; d < 12; d++) {
            for (int cc = 0; cc < 9; cc++) {
                uint64_t ml = g_b2_lo[d][cc], mh = g_b2_hi[d][cc];
                for (int i2 = 0; i2 < N2; i2++) {
                    c3_b2[d][cc][i2] = static_cast<uint16_t>(
                        __builtin_popcountll(s_lo[i2] & ml) +
                        __builtin_popcountll(s_hi[i2] & mh)
                    );
                }
            }
        }
        if (need_B[1]) {
            for (int d1 = 0; d1 < 4; d1++) {
                int ds = g_b1_src_dir[d1];
                for (int c1 = 0; c1 < 3; c1++) {
                    int m0 = g_b1_src_c[d1][c1][0];
                    int m1 = g_b1_src_c[d1][c1][1];
                    int m2 = g_b1_src_c[d1][c1][2];
                    for (int i2 = 0; i2 < N2; i2++) {
                        c3_b1[d1][c1][i2] = static_cast<uint16_t>(
                            c3_b2[ds][m0][i2] + c3_b2[ds][m1][i2] + c3_b2[ds][m2][i2]
                        );
                    }
                }
            }
        }
    }
    if (need_B[0]) {
        for (int i2 = 0; i2 < N2; i2++) {
            c3_b0[i2] = static_cast<uint16_t>(
                __builtin_popcountll(s_lo[i2]) + __builtin_popcountll(s_hi[i2])
            );
        }
    }

    uint16_t a_sum[NC2];
    static constexpr int64_t pow2[5] = {1, 2, 4, 8, 16};
    static constexpr int64_t pow3[3] = {1, 3, 9};

    for (int dj = 0; dj < ND3; dj++) {
        int B = g_b_dir_B[dj];
        if (!need_B[B]) continue;
        int nC3 = g_b_dir_nC[dj];
        for (int c3 = 0; c3 < nC3; c3++) {
            const uint16_t *vec = (B == 0) ? c3_b0 : ((B == 1) ? c3_b1[dj - 1][c3] : c3_b2[dj - 5][c3]);
            static constexpr int off4 = 127;
            for (int d4 = 0; d4 < 24; d4++) {
                for (int c4 = 0; c4 < 16; c4++) {
                    uint16_t s = 0;
                    const uint8_t *pts = g_a4_pts[d4][c4];
                    for (int t = 0; t < 16; t++) s += vec[pts[t]];
                    a_sum[off4 + d4 * 16 + c4] = s;
                }
            }
            if (need_AB[4][B]) {
                int64_t scale = pow2[4] * pow3[B];
                int max_h = -1, max_di = -1, max_c2 = -1;
                for (int d4 = 0; d4 < 24; d4++) {
                    int base = off4 + d4 * 16;
                    for (int c4 = 0; c4 < 16; c4++) {
                        int h = a_sum[base + c4];
                        if (h > max_h) { max_h = h; max_di = 22 + d4; max_c2 = c4; }
                    }
                }
                int64_t num = static_cast<int64_t>(max_h) * scale;
                if (local_best.num[4][B] < 0 ||
                    (__int128)num * local_best.den[4][B] > (__int128)local_best.num[4][B] * s_cnt) {
                    local_best.num[4][B] = num;
                    local_best.den[4][B] = s_cnt;
                    local_best.info[4][B][0] = max_di;
                    local_best.info[4][B][1] = dj;
                    local_best.info[4][B][2] = max_h;
                    local_best.c[4][B][0] = max_c2;
                    local_best.c[4][B][1] = c3;
                    for (int m = 0; m < NP; m++) local_best.rep[4][B][m] = cur_rep[m];
                }
            }
            for (int di = 21; di >= 0; di--) {
                int A = g_a_dir_A[di];
                int ch = g_a_parent_child_dir[di];
                int ch_off = g_a_dir_off[ch];
                int off = g_a_dir_off[di];
                int nC = g_a_dir_nC[di];
                int step = g_a_c2_step[di];
                for (int c2 = 0; c2 < nC; c2++) {
                    a_sum[off + c2] = static_cast<uint16_t>(a_sum[ch_off + c2] + a_sum[ch_off + c2 + step]);
                }
                if (need_AB[A][B]) {
                    int64_t scale = pow2[A] * pow3[B];
                    int max_h = -1, max_c2 = -1;
                    for (int c2 = 0; c2 < nC; c2++) {
                        int h = a_sum[off + c2];
                        if (h > max_h) { max_h = h; max_c2 = c2; }
                    }
                    int64_t num = static_cast<int64_t>(max_h) * scale;
                    if (local_best.num[A][B] < 0 ||
                        (__int128)num * local_best.den[A][B] > (__int128)local_best.num[A][B] * s_cnt) {
                        local_best.num[A][B] = num;
                        local_best.den[A][B] = s_cnt;
                        local_best.info[A][B][0] = di;
                        local_best.info[A][B][1] = dj;
                        local_best.info[A][B][2] = max_h;
                        local_best.c[A][B][0] = max_c2;
                        local_best.c[A][B][1] = c3;
                        for (int m = 0; m < NP; m++) local_best.rep[A][B][m] = cur_rep[m];
                    }
                }
            }
        }
    }
}

static void rec(
    int k,
    const uint64_t *u_lo,
    const uint64_t *u_hi,
    int *cur_rep,
    int mode_pass,
    int pass1_lim,
    const int64_t ref_num[5][3],
    const int64_t ref_den[5][3],
    BucketBest &local_best
) {
    if (k == NP) {
        uint64_t s_lo[N2], s_hi[N2];
        int s_cnt = 0;
        for (int i2 = 0; i2 < N2; i2++) {
            uint64_t a = ~u_lo[i2];
            uint64_t b = (~u_hi[i2]) & FULL_HI;
            s_lo[i2] = a;
            s_hi[i2] = b;
            s_cnt += __builtin_popcountll(a) + __builtin_popcountll(b);
        }
        local_best.seen++;
        if (s_cnt < local_best.min_surv) {
            local_best.min_surv = s_cnt;
            for (int i = 0; i < NP; i++) local_best.worst_rep[i] = cur_rep[i];
        }
        if (mode_pass == 1 && s_cnt > pass1_lim) return;
        eval_orbit(s_lo, s_hi, s_cnt, cur_rep, mode_pass, ref_num, ref_den, local_best);
        return;
    }
    uint64_t nu_lo[N2], nu_hi[N2];
    for (int r = 0; r < g_n_reps[k]; r++) {
        const uint64_t *ml = g_m_lo[k] + static_cast<size_t>(r) * N2;
        const uint64_t *mh = g_m_hi[k] + static_cast<size_t>(r) * N2;
        for (int i2 = 0; i2 < N2; i2++) {
            nu_lo[i2] = u_lo[i2] | ml[i2];
            nu_hi[i2] = u_hi[i2] | mh[i2];
        }
        cur_rep[k] = r;
        rec(k + 1, nu_lo, nu_hi, cur_rep, mode_pass, pass1_lim, ref_num, ref_den, local_best);
    }
}

static BucketBest run_parallel_pass(int mode_pass, int pass1_lim, const int64_t ref_num[5][3], const int64_t ref_den[5][3]) {
    // Parallelize over (r0, r1, r2, r3, r4) tuples — plenty of balanced work for OpenMP
    struct Prefix { int r[5]; };
    std::vector<Prefix> prefixes;
    for (int r0 = 0; r0 < g_n_reps[0]; r0++)
      for (int r1 = 0; r1 < g_n_reps[1]; r1++)
        for (int r2 = 0; r2 < g_n_reps[2]; r2++)
          for (int r3 = 0; r3 < g_n_reps[3]; r3++)
            for (int r4 = 0; r4 < g_n_reps[4]; r4++)
              prefixes.push_back({{r0, r1, r2, r3, r4}});

    int nthreads = omp_get_max_threads();
    std::vector<BucketBest> tbest(nthreads);
    for (int t = 0; t < nthreads; t++) tbest[t].init_empty();

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < prefixes.size(); idx++) {
        int tid = omp_get_thread_num();
        uint64_t u_lo[N2] = {0}, u_hi[N2] = {0};
        int cur_rep[NP] = {0};
        for (int k = 0; k < 5; k++) {
            int r = prefixes[idx].r[k];
            cur_rep[k] = r;
            const uint64_t *ml = g_m_lo[k] + static_cast<size_t>(r) * N2;
            const uint64_t *mh = g_m_hi[k] + static_cast<size_t>(r) * N2;
            for (int i2 = 0; i2 < N2; i2++) {
                u_lo[i2] |= ml[i2];
                u_hi[i2] |= mh[i2];
            }
        }
        rec(5, u_lo, u_hi, cur_rep, mode_pass, pass1_lim, ref_num, ref_den, tbest[tid]);
    }

    BucketBest out;
    out.init_empty();
    for (int t = 0; t < nthreads; t++) out.merge_from(tbest[t]);
    return out;
}

extern "C" int solve_all_cosets(
    const int *reps_in,
    const uint64_t *all_lo,
    const uint64_t *all_hi,
    const uint64_t *b2_lo_in,
    const uint64_t *b2_hi_in,
    const int *b1_src_dir_in,
    const int *b1_src_c_in,
    const uint8_t *a4_pts_in,
    const int *a_parent_child_dir_in,
    const int *a_c2_step_in,
    const int *a_dir_A_in,
    const int *a_dir_nC_in,
    const int *a_dir_off_in,
    const int *b_dir_B_in,
    const int *b_dir_nC_in,
    const int64_t *alpha_num_in,
    const int64_t *alpha_den_in,
    int p1_lim,
    int64_t *out_num,
    int64_t *out_den,
    int *out_info,
    int *out_c,
    int *out_rep,
    uint64_t *out_stats
) {
    size_t offset = 0;
    for (int k = 0; k < NP; k++) {
        g_n_reps[k] = reps_in[k];
        g_m_lo[k] = all_lo + offset;
        g_m_hi[k] = all_hi + offset;
        offset += static_cast<size_t>(g_n_reps[k]) * N2;
    }
    for (int d = 0; d < 12; d++) {
        for (int cc = 0; cc < 9; cc++) {
            g_b2_lo[d][cc] = b2_lo_in[d * 9 + cc];
            g_b2_hi[d][cc] = b2_hi_in[d * 9 + cc];
        }
    }
    for (int d1 = 0; d1 < 4; d1++) {
        g_b1_src_dir[d1] = b1_src_dir_in[d1];
        for (int c1 = 0; c1 < 3; c1++)
            for (int m = 0; m < 3; m++)
                g_b1_src_c[d1][c1][m] = b1_src_c_in[(d1 * 3 + c1) * 3 + m];
    }
    std::memcpy(g_a4_pts, a4_pts_in, sizeof(g_a4_pts));
    for (int i = 0; i < ND2; i++) {
        g_a_parent_child_dir[i] = a_parent_child_dir_in[i];
        g_a_c2_step[i] = a_c2_step_in[i];
        g_a_dir_A[i] = a_dir_A_in[i];
        g_a_dir_nC[i] = a_dir_nC_in[i];
        g_a_dir_off[i] = a_dir_off_in[i];
    }
    for (int j = 0; j < ND3; j++) {
        g_b_dir_B[j] = b_dir_B_in[j];
        g_b_dir_nC[j] = b_dir_nC_in[j];
    }
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            g_alpha_num[A][B] = alpha_num_in[A * 3 + B];
            g_alpha_den[A][B] = alpha_den_in[A * 3 + B];
        }
    }

    int64_t dummy_num[5][3], dummy_den[5][3];
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            dummy_num[A][B] = (A == 0 && B == 0) ? 1 : -1;
            dummy_den[A][B] = 1;
        }
    }

    BucketBest p1 = run_parallel_pass(1, p1_lim, dummy_num, dummy_den);
    BucketBest p2 = run_parallel_pass(2, p1_lim, p1.num, p1.den);
    p2.merge_from(p1);

    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            int idx = A * 3 + B;
            out_num[idx] = p2.num[A][B];
            out_den[idx] = p2.den[A][B];
            out_info[idx * 3 + 0] = p2.info[A][B][0];
            out_info[idx * 3 + 1] = p2.info[A][B][1];
            out_info[idx * 3 + 2] = p2.info[A][B][2];
            out_c[idx * 2 + 0] = p2.c[A][B][0];
            out_c[idx * 2 + 1] = p2.c[A][B][1];
            for (int k = 0; k < NP; k++) out_rep[idx * NP + k] = p2.rep[A][B][k];
        }
    }
    out_stats[0] = p1.seen;
    out_stats[1] = p1.evaluated;
    out_stats[2] = p2.evaluated - p1.evaluated;
    out_stats[3] = static_cast<uint64_t>(p1.min_surv);
    out_stats[4] = static_cast<uint64_t>(omp_get_max_threads());
    return 0;
}
"""


def compile_cpp_kernel():
    cpp_path = os.path.join(OUT_DIR, "w18a08_b0b_kernel.cpp")
    so_path = os.path.join(OUT_DIR, "w18a08_b0b_kernel.so")
    with open(cpp_path, "w") as f:
        f.write(CPP_SOURCE)
    subprocess.run(
        ["g++", "-O3", "-std=c++17", "-march=native", "-fopenmp", "-shared", "-fPIC", cpp_path, "-o", so_path],
        check=True,
    )
    return cpp_path, so_path


def verify_witness_pure_python(G_crt, targets, A, d2, c2, B, d3, c3):
    mod2 = 2 ** A
    mod3 = 3 ** B
    l2_set = {
        k2 * 16 + l2
        for k2 in range(16)
        for l2 in range(16)
        if mod2 == 1 or (d2[0] * k2 + d2[1] * l2) % mod2 == c2
    }
    l3_set = {
        k3 * 9 + l3
        for k3 in range(9)
        for l3 in range(9)
        if mod3 == 1 or (d3[0] * k3 + d3[1] * l3) % mod3 == c3
    }
    Lsz = len(l2_set) * len(l3_set)
    check(Lsz == 20736 // (mod2 * mod3), "L size mismatch")
    s_cnt = 0
    hit = 0
    rows = [G_crt[p] for p in P]
    for i2 in range(256):
        in_l2 = i2 in l2_set
        base = i2 * 81
        for i3 in range(81):
            idx = base + i3
            alive = True
            for r, t in zip(rows, targets):
                if r[idx] == t:
                    alive = False
                    break
            if alive:
                s_cnt += 1
                if in_l2 and (i3 in l3_set):
                    hit += 1
    return hit, s_cnt, Lsz


def compute_C_eff_coupled(rho_table):
    def mult(a, b):
        return int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == b == 0))

    a_buckets = ((0, 0), (1, 1), (2, 2), (3, 3), (4, None))
    b_buckets = ((0, 0), (1, 1), (2, None))
    A_ker = [[exponent_bucket_kernel(2, x, y) for y in a_buckets] for x in a_buckets]
    B_ker = [[exponent_bucket_kernel(3, x, y) for y in b_buckets] for x in b_buckets]
    raw = F(0)
    total = F(0)
    for ia, xa in enumerate(a_buckets):
        for ic, xc in enumerate(a_buckets):
            max_a = min(4, max(xa[0], xc[0]))
            for ib, xb in enumerate(b_buckets):
                for id_, xd in enumerate(b_buckets):
                    max_b = min(2, max(xb[0], xd[0]))
                    m = mult(xa[0], xb[0]) * mult(xc[0], xd[0])
                    if m == 0:
                        continue
                    w = m * A_ker[ia][ic] * B_ker[ib][id_]
                    raw += w
                    rho_val = rho_table[(max_a, max_b)]
                    if max_a == 0 and max_b == 0:
                        total += F(m) * min(F(1), rho_val)
                    elif max_a == 1 and max_b == 0:
                        total += F(m) * min(F(1), rho_val * F(1, 2))
                    else:
                        total += w * rho_val
    check(raw == F(63, 4), f"raw mismatch: {raw}")
    return total


def main():
    t0 = time.perf_counter()
    print("=== Wave 18A-08 Task 1: Independent Exact 248,832-Orbit B0b Replay ===")
    with open(RHO_TABLE_JSON) as f:
        ref = json.load(f)

    R, masks_crt, G_crt = build_orbits_crt()
    d2_meta, l2_pts, d3_meta, l3_pts = build_cosets()

    # Build hierarchical rollup tables
    d2_lookup = {d2_meta[i]: i for i in range(46)}
    a_parent_child_dir = [0] * 46
    a_c2_step = [0] * 46
    a_dir_A = [0] * 46
    a_dir_nC = [0] * 46
    a_dir_off = [0] * 46
    off = 0
    for di, (A, d2) in enumerate(d2_meta):
        a_dir_A[di] = A
        a_dir_nC[di] = 2 ** A
        a_dir_off[di] = off
        off += 2 ** A
    check(off == 511, "2-adic offset mismatch")
    for di, (A, d2) in enumerate(d2_meta):
        if A < 4:
            ch = d2_lookup[(1, (1, 0))] if A == 0 else d2_lookup[(A + 1, d2)]
            a_parent_child_dir[di] = ch
            a_c2_step[di] = 2 ** A
            ch_off = a_dir_off[ch]
            for c2 in range(2 ** A):
                p_set = set(l2_pts[a_dir_off[di] + c2])
                c_a = set(l2_pts[ch_off + c2])
                c_b = set(l2_pts[ch_off + c2 + 2 ** A])
                check(c_a.isdisjoint(c_b) and (c_a | c_b) == p_set, f"2-adic rollup error at {di},{c2}")

    a4_pts_arr = (ctypes.c_uint8 * (24 * 16 * 16))()
    for d4 in range(24):
        base = 127 + d4 * 16
        for c4 in range(16):
            pts = l2_pts[base + c4]
            check(len(pts) == 16, "a4 coset size != 16")
            for t, v in enumerate(pts):
                a4_pts_arr[(d4 * 16 + c4) * 16 + t] = v

    d3_lookup = {d3_meta[j]: j for j in range(17)}
    b_dir_B = [0] * 17
    b_dir_nC = [0] * 17
    for dj, (B, d3) in enumerate(d3_meta):
        b_dir_B[dj] = B
        b_dir_nC[dj] = 3 ** B

    b2_lo_arr = (ctypes.c_uint64 * (12 * 9))()
    b2_hi_arr = (ctypes.c_uint64 * (12 * 9))()
    for d in range(12):
        base = 13 + d * 9
        for cc in range(9):
            ml, mh = 0, 0
            for i3 in l3_pts[base + cc]:
                if i3 < 64:
                    ml |= 1 << i3
                else:
                    mh |= 1 << (i3 - 64)
            b2_lo_arr[d * 9 + cc] = ml
            b2_hi_arr[d * 9 + cc] = mh

    b1_src_dir = (ctypes.c_int * 4)()
    b1_src_c = (ctypes.c_int * (4 * 3 * 3))()
    for d1 in range(4):
        _, d3 = d3_meta[1 + d1]
        ds = d3_lookup[(2, d3)] - 5
        b1_src_dir[d1] = ds
        for c1 in range(3):
            p_set = set(l3_pts[1 + d1 * 3 + c1])
            u_set = set()
            for m in range(3):
                c2 = c1 + 3 * m
                b1_src_c[(d1 * 3 + c1) * 3 + m] = c2
                u_set |= set(l3_pts[13 + ds * 9 + c2])
            check(u_set == p_set, f"3-adic rollup error at {d1},{c1}")

    reps_arr = (ctypes.c_int * 8)(*[len(r) for r in R])
    tot_reps = sum(len(r) for r in R)
    all_lo = (ctypes.c_uint64 * (tot_reps * 256))()
    all_hi = (ctypes.c_uint64 * (tot_reps * 256))()
    pos = 0
    for k in range(8):
        for lo, hi in masks_crt[k]:
            for i2 in range(256):
                all_lo[pos] = lo[i2]
                all_hi[pos] = hi[i2]
                pos += 1

    # Exact decoupled upper bounds alpha_exact(A, B) for safe exact pruning
    decoupled_alpha = {
        (0, 0): F(2257, 5184), (0, 1): F(533, 864), (0, 2): F(179, 288),
        (1, 0): F(211, 288),   (1, 1): F(41, 48),   (1, 2): F(41, 48),
        (2, 0): F(107, 144),   (2, 1): F(7, 8),     (2, 2): F(7, 8),
        (3, 0): F(107, 144),   (3, 1): F(7, 8),     (3, 2): F(7, 8),
        (4, 0): F(107, 144),   (4, 1): F(7, 8),     (4, 2): F(7, 8),
    }
    alpha_num_arr = (ctypes.c_int64 * 15)(*[decoupled_alpha[(A, B)].numerator for A in range(5) for B in range(3)])
    alpha_den_arr = (ctypes.c_int64 * 15)(*[decoupled_alpha[(A, B)].denominator for A in range(5) for B in range(3)])

    cpp_path, so_path = compile_cpp_kernel()
    lib = ctypes.CDLL(so_path)
    out_num = (ctypes.c_int64 * 15)()
    out_den = (ctypes.c_int64 * 15)()
    out_info = (ctypes.c_int * (15 * 3))()
    out_c = (ctypes.c_int * (15 * 2))()
    out_rep = (ctypes.c_int * (15 * 8))()
    out_stats = (ctypes.c_uint64 * 5)()

    setup_s = time.perf_counter() - t0
    print(f"Setup + g++ compile: {setup_s:.2f}s. Running parallel exact C++17 OpenMP sweep...")
    t1 = time.perf_counter()
    lib.solve_all_cosets(
        reps_arr, all_lo, all_hi,
        b2_lo_arr, b2_hi_arr, b1_src_dir, b1_src_c, a4_pts_arr,
        (ctypes.c_int * 46)(*a_parent_child_dir),
        (ctypes.c_int * 46)(*a_c2_step),
        (ctypes.c_int * 46)(*a_dir_A),
        (ctypes.c_int * 46)(*a_dir_nC),
        (ctypes.c_int * 46)(*a_dir_off),
        (ctypes.c_int * 17)(*b_dir_B),
        (ctypes.c_int * 17)(*b_dir_nC),
        alpha_num_arr, alpha_den_arr,
        9060,
        out_num, out_den, out_info, out_c, out_rep, out_stats,
    )
    sweep_s = time.perf_counter() - t1
    seen, p1_eval, p2_eval, min_surv, nthreads = [int(x) for x in out_stats]
    print(f"Sweep completed in {sweep_s:.2f}s ({nthreads} OpenMP threads): "
          f"seen={seen}, p1_eval={p1_eval}, p2_eval={p2_eval}, min_surv={min_surv}")

    check(seen == EXPECTED_ORBITS, f"Expected {EXPECTED_ORBITS} orbits, got {seen}")
    check(min_surv == EXPECTED_MIN_SURV, f"Expected min_surv {EXPECTED_MIN_SURV}, got {min_surv}")

    rho_replayed = {}
    bucket_comparison = {}
    all_buckets_match = True
    for A in range(5):
        for B in range(3):
            key = f"({A},{B})"
            idx = A * 3 + B
            ref_b = ref["buckets"][key]
            ref_rho = F(ref_b["rho_exact"])
            if (A, B) == (0, 0):
                rho_val = F(1, 1)
                match = (rho_val == ref_rho)
                if not match:
                    all_buckets_match = False
                rho_replayed[(0, 0)] = rho_val
                bucket_comparison[key] = {
                    "replayed_rho_exact": str(rho_val),
                    "ref_rho_exact": str(ref_rho),
                    "exact_match": match,
                }
                continue
            di = out_info[idx * 3 + 0]
            dj = out_info[idx * 3 + 1]
            hit_c = out_info[idx * 3 + 2]
            c2 = out_c[idx * 2 + 0]
            c3 = out_c[idx * 2 + 1]
            rep = tuple(out_rep[idx * 8 + k] for k in range(8))
            targets = tuple(R[k][rep[k]] for k in range(8))
            Ad, d2 = d2_meta[di]
            Bd, d3 = d3_meta[dj]
            check(Ad == A and Bd == B, f"Bucket metadata mismatch at {key}")

            hit_py, s_py, Lsz = verify_witness_pure_python(G_crt, targets, A, d2, c2, B, d3, c3)
            check(hit_py == hit_c and s_py == out_den[idx], f"Pure-Python witness mismatch at {key}")
            rho_val = F(20736, Lsz) * F(hit_py, s_py)
            check(rho_val == F(out_num[idx], out_den[idx]), f"Fraction mismatch at {key}")
            match = (rho_val == ref_rho)
            if not match:
                all_buckets_match = False
            rho_replayed[(A, B)] = rho_val
            bucket_comparison[key] = {
                "replayed_rho_exact": str(rho_val),
                "ref_rho_exact": str(ref_rho),
                "exact_match": match,
                "hit": hit_py,
                "L_size": Lsz,
                "S_t": s_py,
                "targets": list(targets),
                "d2": list(d2),
                "c2": c2,
                "d3": list(d3),
                "c3": c3,
            }
            print(f"  {key}: {rho_val}  ref={ref_rho}  MATCH={match}  (hit={hit_py}, |L|={Lsz}, |S|={s_py})")

    c_eff = compute_C_eff_coupled(rho_replayed)
    max_rho = max(rho_replayed.values())
    total_s = time.perf_counter() - t0

    c_eff_match = (c_eff == EXPECTED_C_EFF and str(c_eff) == ref["C_eff_coupled"])
    max_rho_match = (max_rho == EXPECTED_MAX_RHO)

    print(f"\nC_eff_coupled = {c_eff}  (match={c_eff_match})")
    print(f"max_rho       = {max_rho}  (match={max_rho_match})")
    print(f"all_buckets_match = {all_buckets_match}")
    print(f"Total runtime = {total_s:.2f}s")

    out_json = os.path.join(OUT_DIR, "w18a08_rho_replay_results.json")
    payload = {
        "script": os.path.abspath(__file__),
        "cpp_kernel": cpp_path,
        "reference_rho_table": RHO_TABLE_JSON,
        "orbits_swept": seen,
        "pass1_eval": p1_eval,
        "pass2_eval": p2_eval,
        "min_survivors": min_surv,
        "openmp_threads": nthreads,
        "all_buckets_exact_match": all_buckets_match,
        "C_eff_coupled_replayed": str(c_eff),
        "C_eff_coupled_expected": str(EXPECTED_C_EFF),
        "C_eff_coupled_exact_match": c_eff_match,
        "max_rho_replayed": str(max_rho),
        "max_rho_expected": str(EXPECTED_MAX_RHO),
        "max_rho_exact_match": max_rho_match,
        "D2_D3_unconditional_status": "UNCONDITIONAL" if (all_buckets_match and c_eff_match and max_rho_match) else "FAILED",
        "setup_compile_s": round(setup_s, 3),
        "sweep_s": round(sweep_s, 3),
        "total_s": round(total_s, 3),
        "buckets": bucket_comparison,
    }
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Wrote {out_json}")

    if not (all_buckets_match and c_eff_match and max_rho_match):
        raise RuntimeError("Replay verification failed!")


if __name__ == "__main__":
    main()
