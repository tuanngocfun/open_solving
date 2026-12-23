#!/usr/bin/env python3
"""Wave 28B-04: Model B-native 100M Cutoff Extension for q = 83, 89, 97.

Pure exact arbitrary-precision integer arithmetic (Python int / fractions.Fraction
+ inline-compiled libgmp mpz_t accelerator; 0 floats in math, 0 bare asserts,
runnable under `python3 -O`).

Joint D_{5,7} = 20/17 (Model B), deterministic Miller-Rabin (bases 2..37,
exact for n < 3.317 * 10^24), and full S x S exact `dp1_all_sxs_exact_full_diag_sub`
INCLUDING complete off-diag (v_q1*v_q2 - 1) multiset handling at BOTH 30M
(bit-for-bit parity vs W26B-04 & W27A-01) and 100M.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from time import perf_counter
import ctypes
import hashlib
import json
import subprocess
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"

RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W21A02_JSON = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16/w21a02_modelb_heavy16_results.json"
W24A04_JSON = "/working_dir/c_e756a40856895973/w24a04_full_ledger_compatibility_results.json"
W26B04_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave26_bundle/w26b04_q83_89_97_modelb_30m_results.json"
W27A01_JSON = "/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/wave27_bundle/w27a01_q83_89_97_offdiag_audit_results.json"

for _p in (W17_DIR, W15B03_DIR, W21A02_DIR, W22B02_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import w17a01_heavy16_m385 as w17
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff
import w21a02_modelb_heavy16 as w21
import w22b02_q31_weighted_pilot as w22

# ---------- Pinned Schedule Constants (exact int / Fraction only) ----------
QS = (83, 89, 97)
DELTA = F(3, 20)
ETA = F(2257, 5184)
D0 = F(5184, 2257)
D0_NUM, D0_DEN = D0.numerator, D0.denominator
D_PRIOR = F(20, 17)
M_WHEEL = 385            # 5 * 7 * 11
DMAX = 5000
S_MAX = 16
T_MAX = 10
S = 10 ** 24
B = 10 ** 40

CUTOFF_30M = 30_000_000
CUTOFF_100M = 100_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981

OUT_DIR = Path("/working_dir/c_026a3d6bbf598d54")

# ---------- Exact libgmp C Accelerator (0 floats, mpz_fdiv_q everywhere) ----------
GMP_C_CODE = r"""
#include <gmp.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static void mpz_set_cstr(mpz_t out, const char *s) {
    mpz_set_str(out, s, 10);
}

static void mpz_cdiv_q_py(mpz_t q, const mpz_t a, const mpz_t b, mpz_t tmp) {
    /* Exact ceiling division matching (a + b - 1) // b for b > 0 */
    mpz_add(tmp, a, b);
    mpz_sub_ui(tmp, tmp, 1);
    mpz_fdiv_q(q, tmp, b);
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static int64_t gcd_i64_mod(int64_t a, int64_t m) {
    int64_t r = a % m;
    if (r < 0) r += m;
    uint64_t x = (uint64_t)r;
    uint64_t y = (uint64_t)m;
    return (int64_t)gcd_u64(x, y);
}

/* ------------------------------------------------------------------------
 * 1) Exact D2+ complex ball dot-product batch over active (s,t) cells.
 *    Pre-parses prefix ball vectors once in C to avoid repeated mpz_set_str.
 *    Matches w21.compute_pos_gcd_case_lo bit-for-bit.
 * ------------------------------------------------------------------------ */
static int g_d2p_M = 0;
static int g_d2p_n_cells = 0;
static mpz_t *g_b_re = NULL;
static mpz_t *g_b_im = NULL;
static mpz_t *g_b_e  = NULL;
static mpz_t *g_b_m  = NULL;
static uint8_t *g_b_e_zero = NULL;

int d2p_init_pref(
    int M, int n_cells,
    const char **b_re_s, const char **b_im_s, const char **b_e_s, const char **b_m_s
) {
    if (g_b_re) {
        int old_n = g_d2p_M * g_d2p_n_cells;
        for (int i = 0; i < old_n; ++i) {
            mpz_clears(g_b_re[i], g_b_im[i], g_b_e[i], g_b_m[i], NULL);
        }
        free(g_b_re); free(g_b_im); free(g_b_e); free(g_b_m); free(g_b_e_zero);
    }
    g_d2p_M = M;
    g_d2p_n_cells = n_cells;
    int total = M * n_cells;
    g_b_re = (mpz_t *)malloc((size_t)total * sizeof(mpz_t));
    g_b_im = (mpz_t *)malloc((size_t)total * sizeof(mpz_t));
    g_b_e  = (mpz_t *)malloc((size_t)total * sizeof(mpz_t));
    g_b_m  = (mpz_t *)malloc((size_t)total * sizeof(mpz_t));
    g_b_e_zero = (uint8_t *)malloc((size_t)total * sizeof(uint8_t));
    for (int i = 0; i < total; ++i) {
        mpz_init_set_str(g_b_re[i], b_re_s[i], 10);
        mpz_init_set_str(g_b_im[i], b_im_s[i], 10);
        mpz_init_set_str(g_b_e[i],  b_e_s[i],  10);
        mpz_init_set_str(g_b_m[i],  b_m_s[i],  10);
        g_b_e_zero[i] = (uint8_t)(mpz_sgn(g_b_e[i]) == 0);
    }
    return 0;
}

int d2p_dot_cached(
    int M,
    int n_st,
    const int32_t *cell_idxs,
    const char **t_re_s, const char **t_im_s, const char **t_e_s, const char **t_m_s,
    const char *S_str,
    const char *B_str,
    char **out_m_lo_s
) {
    mpz_t S_z, B_z, Bm1_z;
    mpz_init_set_str(S_z, S_str, 10);
    mpz_init_set_str(B_z, B_str, 10);
    mpz_init(Bm1_z);
    mpz_sub_ui(Bm1_z, B_z, 1);

    mpz_t *t_re = (mpz_t *)malloc((size_t)M * sizeof(mpz_t));
    mpz_t *t_im = (mpz_t *)malloc((size_t)M * sizeof(mpz_t));
    mpz_t *t_e  = (mpz_t *)malloc((size_t)M * sizeof(mpz_t));
    mpz_t *t_m  = (mpz_t *)malloc((size_t)M * sizeof(mpz_t));
    int *t_e_zero = (int *)malloc((size_t)M * sizeof(int));
    for (int c = 0; c < M; ++c) {
        mpz_init_set_str(t_re[c], t_re_s[c], 10);
        mpz_init_set_str(t_im[c], t_im_s[c], 10);
        mpz_init_set_str(t_e[c],  t_e_s[c],  10);
        mpz_init_set_str(t_m[c],  t_m_s[c],  10);
        t_e_zero[c] = (mpz_sgn(t_e[c]) == 0);
    }

    mpz_t pr, pi, nr, ni, tmp1, tmp2, re_sum, rad_sum, diff, m_lo;
    mpz_inits(pr, pi, nr, ni, tmp1, tmp2, re_sum, rad_sum, diff, m_lo, NULL);

    for (int k = 0; k < n_st; ++k) {
        int off = cell_idxs[k] * M;
        mpz_set_ui(re_sum, 0);
        mpz_set_ui(rad_sum, 0);
        for (int c = 0; c < M; ++c) {
            int idx = off + c;
            mpz_mul(pr, g_b_re[idx], t_re[c]);
            mpz_submul(pr, g_b_im[idx], t_im[c]);
            mpz_fdiv_q(nr, pr, B_z);
            mpz_add(re_sum, re_sum, nr);

            if (g_b_e_zero[idx] && t_e_zero[c]) {
                mpz_mul(pi, g_b_re[idx], t_im[c]);
                mpz_addmul(pi, g_b_im[idx], t_re[c]);
                mpz_fdiv_q(ni, pi, B_z);
                mpz_mul(tmp1, nr, B_z);
                mpz_mul(tmp2, ni, B_z);
                if (mpz_cmp(pr, tmp1) != 0 || mpz_cmp(pi, tmp2) != 0) {
                    mpz_add_ui(rad_sum, rad_sum, 2);
                }
            } else {
                mpz_mul(tmp1, g_b_e[idx], t_m[c]);
                mpz_addmul(tmp1, t_e[c], g_b_m[idx]);
                mpz_addmul(tmp1, g_b_e[idx], t_e[c]);
                mpz_add(tmp1, tmp1, Bm1_z);
                mpz_fdiv_q(tmp2, tmp1, B_z);
                mpz_add_ui(tmp2, tmp2, 2);
                mpz_add(rad_sum, rad_sum, tmp2);
            }
        }
        mpz_sub(diff, re_sum, rad_sum);
        mpz_mul(tmp1, diff, S_z);
        mpz_fdiv_q(m_lo, tmp1, B_z);
        mpz_get_str(out_m_lo_s[k], 10, m_lo);
    }

    for (int c = 0; c < M; ++c) {
        mpz_clears(t_re[c], t_im[c], t_e[c], t_m[c], NULL);
    }
    free(t_re); free(t_im); free(t_e); free(t_m); free(t_e_zero);
    mpz_clears(S_z, B_z, Bm1_z, pr, pi, nr, ni, tmp1, tmp2, re_sum, rad_sum, diff, m_lo, NULL);
    return 0;
}

/* ------------------------------------------------------------------------
 * 2) Exact cross_c1c2_hi_S matching w21.compute_cross_c1c2_hi_S bit-for-bit.
 * ------------------------------------------------------------------------ */
int cross_c1c2_hi_exact(
    int n1, const uint64_t *u1, const uint32_t *m1,
    const int32_t *off1, const int32_t *len1,
    const int32_t *a1_flat, const int32_t *b1_flat, const char **w1_flat_s,
    int n2, const uint64_t *u2, const uint32_t *m2,
    const int32_t *off2, const int32_t *len2,
    const int32_t *a2_flat, const int32_t *b2_flat, const char **w2_flat_s,
    int maxA, int maxB, const char **rho_cell_flat_s,
    int maxD, const char **dn_s, const char **dd_s,
    const char *B2_str,
    char *out_tot_s
) {
    mpz_t B2_z, tot, inner, tmp1, tmp2, lcm_z, den_z;
    mpz_inits(B2_z, tot, inner, tmp1, tmp2, lcm_z, den_z, NULL);
    mpz_set_str(B2_z, B2_str, 10);
    mpz_set_ui(tot, 0);

    int n_w1 = off1[n1 - 1] + len1[n1 - 1];
    int n_w2 = off2[n2 - 1] + len2[n2 - 1];
    int n_rho = (maxA + 1) * (maxB + 1);

    mpz_t *w1 = (mpz_t *)malloc((size_t)n_w1 * sizeof(mpz_t));
    mpz_t *w2 = (mpz_t *)malloc((size_t)n_w2 * sizeof(mpz_t));
    mpz_t *rc = (mpz_t *)malloc((size_t)n_rho * sizeof(mpz_t));
    mpz_t *dn = (mpz_t *)malloc((size_t)maxD * sizeof(mpz_t));
    mpz_t *dd = (mpz_t *)malloc((size_t)maxD * sizeof(mpz_t));

    for (int i = 0; i < n_w1; ++i) mpz_init_set_str(w1[i], w1_flat_s[i], 10);
    for (int i = 0; i < n_w2; ++i) mpz_init_set_str(w2[i], w2_flat_s[i], 10);
    for (int i = 0; i < n_rho; ++i) mpz_init_set_str(rc[i], rho_cell_flat_s[i], 10);
    for (int i = 0; i < maxD; ++i) {
        mpz_init_set_str(dn[i], dn_s[i], 10);
        mpz_init_set_str(dd[i], dd_s[i], 10);
    }

    int strideB = maxB + 1;
    for (int i = 0; i < n1; ++i) {
        uint64_t ui = u1[i];
        uint32_t mi = m1[i];
        int o1 = off1[i], l1 = len1[i];
        for (int j = 0; j < n2; ++j) {
            uint64_t uj = u2[j];
            uint32_t mj = m2[j];
            int o2 = off2[j], l2 = len2[j];
            mpz_set_ui(inner, 0);
            for (int p = 0; p < l1; ++p) {
                int ap = a1_flat[o1 + p], bp = b1_flat[o1 + p];
                for (int q = 0; q < l2; ++q) {
                    int aq = a2_flat[o2 + q], bq = b2_flat[o2 + q];
                    int A = ap >= aq ? ap : aq;
                    int Be = bp >= bq ? bp : bq;
                    mpz_mul(tmp1, w1[o1 + p], w2[o2 + q]);
                    mpz_addmul(inner, tmp1, rc[A * strideB + Be]);
                }
            }
            uint64_t g = gcd_u64(ui, uj);
            uint64_t lcm_u = (ui / g) * uj;
            int pop = 1 + __builtin_popcount(mi | mj);
            /* num = 2 * dn[pop] * inner; den = dd[pop] * lcm_u * B2 */
            mpz_mul(tmp1, dn[pop], inner);
            mpz_mul_ui(tmp1, tmp1, 2);
            mpz_mul_ui(den_z, dd[pop], (unsigned long)lcm_u);
            mpz_mul(den_z, den_z, B2_z);
            mpz_cdiv_q_py(tmp2, tmp1, den_z, lcm_z);
            mpz_add(tot, tot, tmp2);
        }
    }
    mpz_get_str(out_tot_s, 10, tot);

    for (int i = 0; i < n_w1; ++i) mpz_clear(w1[i]);
    for (int i = 0; i < n_w2; ++i) mpz_clear(w2[i]);
    for (int i = 0; i < n_rho; ++i) mpz_clear(rc[i]);
    for (int i = 0; i < maxD; ++i) { mpz_clear(dn[i]); mpz_clear(dd[i]); }
    free(w1); free(w2); free(rc); free(dn); free(dd);
    mpz_clears(B2_z, tot, inner, tmp1, tmp2, lcm_z, den_z, NULL);
    return 0;
}

/* ------------------------------------------------------------------------
 * 3) Exact S x S Model B group-pair evaluation matching W26B-04 & W27A-01
 *    bit-for-bit. Returns 16 exact decimal accumulator strings.
 * ------------------------------------------------------------------------ */
int sxs_eval_all_groups(
    int n_items,
    const int32_t *a_arr, const int32_t *b_arr,
    const int32_t *vq_arr, const int32_t *h57_arr, const int32_t *ng11_arr,
    const uint64_t *mask_arr,
    const char **dodd_s,
    const int32_t *od_off, const int32_t *od_len,
    const int32_t *od_r, const int32_t *od_v,
    const int64_t *od_ga, const int64_t *od_gb, const int64_t *od_m,
    int n_groups,
    const int32_t *grp_off, const int32_t *grp_len,
    const char **gp_an_num_n_s, const char **gp_aff_base_den_s,
    int max_rho_a, int max_rho_b, const int64_t *rho_n_mat, const int64_t *rho_d_mat,
    int max_p2, const char **p2_s,
    int max_p3, const char **p3_s,
    int max_vq2, const char **qpow_s,
    int max_dp, const char **dp_n_s, const char **dp_d_s,
    const char *S_str,
    char **out_16_s,
    int64_t *out_4_i64
) {
    mpz_t S_z, TWO_S_z;
    mpz_inits(S_z, TWO_S_z, NULL);
    mpz_set_str(S_z, S_str, 10);
    mpz_mul_ui(TWO_S_z, S_z, 2);

    mpz_t *dodd = (mpz_t *)malloc((size_t)n_items * sizeof(mpz_t));
    for (int i = 0; i < n_items; ++i) mpz_init_set_str(dodd[i], dodd_s[i], 10);

    mpz_t *p2 = (mpz_t *)malloc((size_t)max_p2 * sizeof(mpz_t));
    mpz_t *p3 = (mpz_t *)malloc((size_t)max_p3 * sizeof(mpz_t));
    mpz_t *qpow = (mpz_t *)malloc((size_t)max_vq2 * sizeof(mpz_t));
    mpz_t *dp_n = (mpz_t *)malloc((size_t)max_dp * sizeof(mpz_t));
    mpz_t *dp_d = (mpz_t *)malloc((size_t)max_dp * sizeof(mpz_t));
    for (int i = 0; i < max_p2; ++i) mpz_init_set_str(p2[i], p2_s[i], 10);
    for (int i = 0; i < max_p3; ++i) mpz_init_set_str(p3[i], p3_s[i], 10);
    for (int i = 0; i < max_vq2; ++i) mpz_init_set_str(qpow[i], qpow_s[i], 10);
    for (int i = 0; i < max_dp; ++i) {
        mpz_init_set_str(dp_n[i], dp_n_s[i], 10);
        mpz_init_set_str(dp_d[i], dp_d_s[i], 10);
    }

    mpz_t acc[16];
    for (int k = 0; k < 16; ++k) mpz_init_set_ui(acc[k], 0);
    /* acc mapping:
       0: gen_all_lo
       1: comb_mb_all_save_lo
       2: comb_dp1_all_save_lo
       3: diag_gen_mb_lo
       4: diag_mb_aff_hi
       5: diag_dp1_aff_hi
       6: diag_dp1_rho_lo
       7: diag_dp1_unif_lo
       8: off_gen_mb_lo
       9: off_mb_hi
      10: off_dp1_hi
      11: off_dp1_save_over_mb_lo
      12: diag_wp_excess_dp1_aff_hi
      13: diag_wp_excess_mb_hi
      14: off_wp_excess_dp1_hi
      15: off_wp_excess_mb_hi
    */
    int64_t n_off_dp1_aff_wins = 0;
    int64_t n_off_dp1_rho_wins = 0;
    int64_t n_off_dir_imp = 0;
    int64_t n_off_wp_exc = 0;

    mpz_t an_num_n, aff_base_den, den23, rd_den23, tail_den, aff_den;
    mpz_t den_odd, rat_num, rat_den, rpow_z;
    mpz_t mb_num_S, mb_den, mb_lo, mb_hi, dp1_num_S, dp1_lo, dp1_hi;
    mpz_t gen_mb_lo, gen_mb_hi, aff_mb_hi, aff_used_mb_hi, comb_mb_hi;
    mpz_t gen_dp1_lo, gen_dp1_hi, aff_dp1_hi, raw_dp1_hi, comb_dp1_hi;
    mpz_t tmp1, tmp2, ctmp;
    mpz_inits(an_num_n, aff_base_den, den23, rd_den23, tail_den, aff_den,
              den_odd, rat_num, rat_den, rpow_z,
              mb_num_S, mb_den, mb_lo, mb_hi, dp1_num_S, dp1_lo, dp1_hi,
              gen_mb_lo, gen_mb_hi, aff_mb_hi, aff_used_mb_hi, comb_mb_hi,
              gen_dp1_lo, gen_dp1_hi, aff_dp1_hi, raw_dp1_hi, comb_dp1_hi,
              tmp1, tmp2, ctmp, NULL);

    int rho_stride = max_rho_b + 1;

    for (int g1 = 0; g1 < n_groups; ++g1) {
        int o1 = grp_off[g1], n1 = grp_len[g1];
        for (int g2 = g1; g2 < n_groups; ++g2) {
            int o2 = grp_off[g2], n2 = grp_len[g2];
            int gp_idx = g1 * n_groups + g2;
            mpz_set_str(an_num_n, gp_an_num_n_s[gp_idx], 10);
            mpz_set_str(aff_base_den, gp_aff_base_den_s[gp_idx], 10);
            int same_grp = (g1 == g2);

            for (int ii = 0; ii < n1; ++ii) {
                int i = o1 + ii;
                int a1 = a_arr[i], b1 = b_arr[i], vq1 = vq_arr[i];
                int h57_1 = h57_arr[i], ng11_1 = ng11_arr[i];
                uint64_t m1 = mask_arr[i];
                int oo1 = od_off[i], ol1 = od_len[i];

                int j_start = same_grp ? ii : 0;
                int j_end = same_grp ? n1 : n2;
                int o_other = same_grp ? o1 : o2;

                for (int jj = j_start; jj < j_end; ++jj) {
                    int j = o_other + jj;
                    int is_diag = same_grp && (ii == jj);
                    int mult = is_diag ? 1 : 2;

                    int a2 = a_arr[j], b2 = b_arr[j], vq2 = vq_arr[j];
                    int A = a1 >= a2 ? a1 : a2;
                    int B_exp = b1 >= b2 ? b1 : b2;
                    int ac = A < max_rho_a ? A : max_rho_a;
                    int bc = B_exp < max_rho_b ? B_exp : max_rho_b;
                    int64_t rn = rho_n_mat[ac * rho_stride + bc];
                    int64_t rd = rho_d_mat[ac * rho_stride + bc];

                    mpz_mul(den23, p2[A], p3[B_exp]);
                    mpz_mul_ui(rd_den23, den23, (unsigned long)rd);
                    int ta = A > 4 ? (A - 4) : 0;
                    int tb = B_exp > 2 ? (B_exp - 2) : 0;
                    mpz_mul(tail_den, p2[ta], p3[tb]);
                    mpz_mul(aff_den, aff_base_den, tail_den);

                    mpz_set(den_odd, qpow[vq1 + vq2]);
                    mpz_set_ui(rat_num, 1);
                    mpz_set_ui(rat_den, 1);
                    uint64_t m2 = mask_arr[j];
                    int h57_2 = h57_arr[j], ng11_2 = ng11_arr[j];
                    int n_mb_d = 0;
                    int has_rat = 0;

                    if (m1 || m2) {
                        mpz_mul(den_odd, den_odd, dodd[i]);
                        mpz_mul(den_odd, den_odd, dodd[j]);
                        n_mb_d = ((h57_1 || h57_2) ? 1 : 0) + ng11_1 + ng11_2;
                        uint64_t inter = m1 & m2;
                        if (inter) {
                            int oo2 = od_off[j], ol2 = od_len[j];
                            for (int p = 0; p < ol1; ++p) {
                                int r = od_r[oo1 + p];
                                int found = -1;
                                for (int q = 0; q < ol2; ++q) {
                                    if (od_r[oo2 + q] == r) { found = oo2 + q; break; }
                                }
                                if (found >= 0) {
                                    int vx = od_v[oo1 + p], vy = od_v[found];
                                    int mn = vx <= vy ? vx : vy;
                                    mpz_ui_pow_ui(rpow_z, (unsigned long)r, (unsigned long)mn);
                                    mpz_divexact(den_odd, den_odd, rpow_z);
                                    if (r != 5 && r != 7) n_mb_d -= 1;

                                    int64_t ga = od_ga[oo1 + p], gb = od_gb[oo1 + p], ma = od_m[oo1 + p];
                                    int64_t ha = od_ga[found], hb = od_gb[found], mb = od_m[found];
                                    int64_t mt = ma <= mb ? ma : mb;
                                    int64_t det = ga * hb - ha * gb;
                                    int64_t gdet = gcd_i64_mod(det, mt);
                                    mpz_mul_ui(rat_num, rat_num, (unsigned long)gdet);
                                    mpz_mul_ui(rat_den, rat_den, (unsigned long)mt);
                                    has_rat = 1;
                                }
                            }
                        }
                    }

                    if (n_mb_d == 0) {
                        mpz_fdiv_q(mb_lo, S_z, den_odd);
                        mpz_cdiv_q_py(mb_hi, S_z, den_odd, ctmp);
                        if (!is_diag) {
                            mpz_mul_ui(mb_lo, mb_lo, 2);
                            mpz_mul_ui(mb_hi, mb_hi, 2);
                        }
                        mpz_set(dp1_lo, mb_lo);
                        mpz_set(dp1_hi, mb_hi);
                    } else {
                        mpz_mul(mb_num_S, dp_n[n_mb_d], is_diag ? S_z : TWO_S_z);
                        mpz_mul(mb_den, dp_d[n_mb_d], den_odd);
                        mpz_fdiv_q(mb_lo, mb_num_S, mb_den);
                        mpz_cdiv_q_py(mb_hi, mb_num_S, mb_den, ctmp);
                        mpz_set(dp1_num_S, is_diag ? S_z : TWO_S_z);
                        mpz_fdiv_q(dp1_lo, dp1_num_S, den_odd);
                        mpz_cdiv_q_py(dp1_hi, dp1_num_S, den_odd, ctmp);
                    }

                    /* gen_mb_lo, gen_mb_hi */
                    mpz_mul_ui(tmp1, mb_lo, (unsigned long)rn);
                    mpz_fdiv_q(gen_mb_lo, tmp1, rd_den23);
                    mpz_mul_ui(tmp1, mb_hi, (unsigned long)rn);
                    mpz_cdiv_q_py(gen_mb_hi, tmp1, rd_den23, ctmp);

                    /* aff_mb_hi */
                    mpz_mul(tmp1, mb_hi, an_num_n);
                    mpz_cdiv_q_py(aff_mb_hi, tmp1, aff_den, ctmp);
                    mpz_set(aff_used_mb_hi, mpz_cmp(aff_mb_hi, gen_mb_lo) < 0 ? aff_mb_hi : gen_mb_hi);

                    int rat_lt = has_rat && (mpz_cmp(rat_num, rat_den) < 0);
                    if (rat_lt) {
                        mpz_mul(tmp1, aff_used_mb_hi, rat_num);
                        mpz_cdiv_q_py(comb_mb_hi, tmp1, rat_den, ctmp);
                        if (!is_diag) n_off_dir_imp += mult;
                    } else {
                        mpz_set(comb_mb_hi, aff_used_mb_hi);
                    }

                    /* dp1 */
                    mpz_mul_ui(tmp1, dp1_lo, (unsigned long)rn);
                    mpz_fdiv_q(gen_dp1_lo, tmp1, rd_den23);
                    mpz_mul_ui(tmp1, dp1_hi, (unsigned long)rn);
                    mpz_cdiv_q_py(gen_dp1_hi, tmp1, rd_den23, ctmp);

                    mpz_mul(tmp1, dp1_hi, an_num_n);
                    mpz_cdiv_q_py(aff_dp1_hi, tmp1, aff_den, ctmp);
                    if (mpz_cmp(aff_dp1_hi, gen_dp1_hi) < 0) {
                        mpz_set(raw_dp1_hi, aff_dp1_hi);
                        if (!is_diag) n_off_dp1_aff_wins += mult;
                    } else {
                        mpz_set(raw_dp1_hi, gen_dp1_hi);
                        if (!is_diag) n_off_dp1_rho_wins += mult;
                    }

                    if (rat_lt) {
                        mpz_mul(tmp1, raw_dp1_hi, rat_num);
                        mpz_cdiv_q_py(comb_dp1_hi, tmp1, rat_den, ctmp);
                    } else {
                        mpz_set(comb_dp1_hi, raw_dp1_hi);
                    }
                    if (mpz_cmp(comb_dp1_hi, comb_mb_hi) > 0) {
                        mpz_set(comb_dp1_hi, comb_mb_hi);
                    }

                    /* Accumulate */
                    mpz_add(acc[0], acc[0], gen_mb_lo);
                    if (mpz_cmp(comb_mb_hi, gen_mb_lo) < 0) {
                        mpz_sub(tmp1, gen_mb_lo, comb_mb_hi);
                        mpz_add(acc[1], acc[1], tmp1);
                    }
                    if (mpz_cmp(comb_dp1_hi, gen_mb_lo) < 0) {
                        mpz_sub(tmp1, gen_mb_lo, comb_dp1_hi);
                        mpz_add(acc[2], acc[2], tmp1);
                    }

                    if (is_diag) {
                        mpz_add(acc[3], acc[3], gen_mb_lo);
                        mpz_add(acc[4], acc[4], comb_mb_hi);
                        mpz_add(acc[5], acc[5], comb_dp1_hi);
                        mpz_add(acc[6], acc[6], gen_dp1_lo);
                        mpz_fdiv_q(tmp1, dp1_lo, den23);
                        mpz_add(acc[7], acc[7], tmp1);
                        if (vq1 >= 2) {
                            unsigned long exc_mult = (unsigned long)(vq1 * (vq1 - 1));
                            mpz_addmul_ui(acc[12], comb_dp1_hi, exc_mult);
                            mpz_addmul_ui(acc[13], gen_mb_hi, exc_mult);
                        }
                    } else {
                        mpz_add(acc[8], acc[8], gen_mb_lo);
                        mpz_add(acc[9], acc[9], comb_mb_hi);
                        mpz_add(acc[10], acc[10], comb_dp1_hi);
                        if (mpz_cmp(comb_dp1_hi, comb_mb_hi) < 0) {
                            mpz_sub(tmp1, comb_mb_hi, comb_dp1_hi);
                            mpz_add(acc[11], acc[11], tmp1);
                        }
                        int wp = vq1 * vq2;
                        if (wp > 1) {
                            n_off_wp_exc += 2;
                            unsigned long exc_off = (unsigned long)(wp - 1);
                            mpz_addmul_ui(acc[14], comb_dp1_hi, exc_off);
                            mpz_addmul_ui(acc[15], comb_mb_hi, exc_off);
                        }
                    }
                }
            }
        }
    }

    for (int k = 0; k < 16; ++k) {
        mpz_get_str(out_16_s[k], 10, acc[k]);
        mpz_clear(acc[k]);
    }
    out_4_i64[0] = n_off_dp1_aff_wins;
    out_4_i64[1] = n_off_dp1_rho_wins;
    out_4_i64[2] = n_off_dir_imp;
    out_4_i64[3] = n_off_wp_exc;

    for (int i = 0; i < n_items; ++i) mpz_clear(dodd[i]);
    free(dodd);
    for (int i = 0; i < max_p2; ++i) mpz_clear(p2[i]);
    for (int i = 0; i < max_p3; ++i) mpz_clear(p3[i]);
    for (int i = 0; i < max_vq2; ++i) mpz_clear(qpow[i]);
    for (int i = 0; i < max_dp; ++i) { mpz_clear(dp_n[i]); mpz_clear(dp_d[i]); }
    free(p2); free(p3); free(qpow); free(dp_n); free(dp_d);
    mpz_clears(S_z, TWO_S_z, an_num_n, aff_base_den, den23, rd_den23, tail_den, aff_den,
               den_odd, rat_num, rat_den, rpow_z,
               mb_num_S, mb_den, mb_lo, mb_hi, dp1_num_S, dp1_lo, dp1_hi,
               gen_mb_lo, gen_mb_hi, aff_mb_hi, aff_used_mb_hi, comb_mb_hi,
               gen_dp1_lo, gen_dp1_hi, aff_dp1_hi, raw_dp1_hi, comb_dp1_hi,
               tmp1, tmp2, ctmp, NULL);
    return 0;
}
"""


def build_gmp_lib():
    c_path = Path("/tmp/w28b04_gmp_accel.c")
    so_path = Path("/tmp/w28b04_gmp_accel.so")
    c_path.write_text(GMP_C_CODE, encoding="utf-8")
    subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", str(c_path), "-lgmp", "-o", str(so_path)])
    lib = ctypes.CDLL(str(so_path))
    return lib


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def v_p(n, ell):
    c = 0
    while n % ell == 0:
        n //= ell
        c += 1
    return c


def is_prime_det(n):
    """Exact deterministic primality test for n < 3.317 * 10^24 (0 floats)."""
    if n < 2:
        return False
    require(n < MR_LIMIT, f"n={n} exceeds deterministic Miller-Rabin limit")
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1_000_000:
        return True
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR_BASES:
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def frac_str(x):
    if isinstance(x, F):
        return f"{x.numerator}/{x.denominator}"
    return str(x)


def frac_dec_str(x, places=12):
    x = F(x)
    neg = x < 0
    if neg:
        x = -x
    p10 = 10 ** places
    n = (2 * x.numerator * p10 + x.denominator) // (2 * x.denominator)
    q_part, r_part = divmod(n, p10)
    sign = "-" if neg and n != 0 else ""
    return f"{sign}{q_part}.{r_part:0{places}d}"


def fmt_dec_S(scaled_int, scale=S, places=12):
    return w21.fmt_dec_S(scaled_int, scale, places)


def fmt_pct_num(num, den, places=4):
    return w21.fmt_pct_num(num, den, places)


def fmt_pct_diff(val, ref, places=4):
    diff = F(val) - F(ref)
    if ref == 0:
        return "N/A"
    ratio = diff / F(ref)
    neg = ratio < 0
    if neg:
        ratio = -ratio
    p10 = 10 ** places
    scaled = (2 * ratio.numerator * 100 * p10 + ratio.denominator) // (2 * ratio.denominator)
    q_part, r_part = divmod(scaled, p10)
    sign = "-" if neg and scaled != 0 else "+"
    return f"{sign}{q_part}.{r_part:0{places}d}%"


def pack_frac(x, ref=None, places=12):
    d = {"exact": frac_str(x), "dec": frac_dec_str(x, places)}
    if ref is not None:
        d["vs_ref_pct"] = fmt_pct_diff(x, ref, 4)
    return d


def pack_S(scaled_int, ref_S=None, places=12):
    d = {"exact_S": str(scaled_int), "dec": fmt_dec_S(scaled_int, S, places)}
    if ref_S is not None:
        d["delta_S"] = str(scaled_int - ref_S)
        d["delta_dec"] = fmt_dec_S(scaled_int - ref_S, S, places)
        d["vs_ref_pct"] = fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def _c_str_array(py_strs):
    arr = (ctypes.c_char_p * len(py_strs))()
    for i, s in enumerate(py_strs):
        arr[i] = s.encode("ascii") if isinstance(s, str) else s
    return arr


def _c_out_bufs(n, size=256):
    bufs = [ctypes.create_string_buffer(size) for _ in range(n)]
    ptrs = (ctypes.c_char_p * n)(*[ctypes.cast(b, ctypes.c_char_p) for b in bufs])
    return bufs, ptrs


def compute_head_modelb_mr(q, M, cutoff, d_max, rho_map):
    """Exact Model B Case 1 / Case 2 head enumeration using deterministic MR."""
    delta_c1 = defaultdict(F)
    delta_c2 = defaultdict(F)
    h_c1 = {1: F(1)}
    h_c2 = {1: F(1)}
    d_c1 = set()
    d_c2 = set()
    bad_c1_by_um = defaultdict(lambda: defaultdict(F))
    bad_c2_by_um = defaultdict(lambda: defaultdict(F))
    survivors = []
    ded_1d = F(0)
    ded_1d_rho = F(0)
    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_bad_c1 = 0
    n_bad_c2 = 0
    tail_d_odd_orders = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        v5, v7 = v.get(5, 0), v.get(7, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        has_57 = (v5 > 0) or (v7 > 0)
        odd_w_ge11 = F(1)
        mask_ge11 = 0
        for r, _ in fac:
            if r >= 11:
                odd_w_ge11 *= D_PRIOR
                mask_ge11 |= (1 << r)
        odd_w = D_PRIOR * odd_w_ge11 if has_57 else odd_w_ge11
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if not is_prime_det(p):
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                survivors.append((p, e, i, a, b, fac, odd_w))
        n_bad += k_bad
        if not k_bad:
            continue
        u_odd = e // ((1 << a) * (3 ** b))
        vq = v_p(u_odd, q)
        q_pow = q ** vq
        u_ge11_no_q = u_odd // ((5 ** v5) * (7 ** v7) * q_pow)
        if has_57:
            n_bad_c2 += k_bad
            bad_c2_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, (5 ** v5) * (7 ** v7) * q_pow)
        else:
            n_bad_c1 += k_bad
            bad_c1_by_um[(u_ge11_no_q, mask_ge11)][(a, b)] += F(k_bad, q_pow)
        w_1d = F(k_bad, e) * odd_w
        ded_1d += w_1d
        ded_1d_rho += w_1d * rho_map[(min(a, 4), min(b, 2))]
        w = F(k_bad, u_odd) * odd_w_ge11
        dlist = w21.odd_divisor_weights_modelb(fac, d_max, is_case2=has_57)
        if u_odd > d_max:
            tail_d_odd_orders += 1
        if has_57:
            for d_odd, hd in dlist:
                delta_c2[(a, b, d_odd)] += w
                h_c2[d_odd] = hd
                d_c2.add(d_odd)
        else:
            for d_odd, hd in dlist:
                delta_c1[(a, b, d_odd)] += w
                h_c1[d_odd] = hd
                d_c1.add(d_odd)

    return (
        delta_c1, h_c1, sorted(d_c1),
        delta_c2, h_c2, sorted(d_c2),
        bad_c1_by_um, bad_c2_by_um,
        ded_1d, ded_1d_rho, survivors,
        {
            "n_gen": n_gen,
            "n_adm": n_adm,
            "n_bad": n_bad,
            "n_bad_c1_coprime35": n_bad_c1,
            "n_bad_c2_div5or7": n_bad_c2,
            "n_surv": len(survivors),
            "tail_d_odd_orders": tail_d_odd_orders,
        },
    )


def compute_pos_gcd_modelb_lo_gmp(
    lib, q, M, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
    pref_c_cache, lam_mat, s_max, t_max
):
    odd_ge11 = [r for r in prior_ps if r >= 11]
    one_minus_D = w21.b_from_frac(1 - D_PRIOR)

    g5_0 = [w17.local_f_1d_ball(5, 0, psi[c][5 % M], F(1)) for c in range(M)]
    g7_0 = [w17.local_f_1d_ball(7, 0, psi[c][7 % M], F(1)) for c in range(M)]
    f57_joint_1d = [w21.b_add(one_minus_D, w21.b_scale_frac(w21.b_mul(g5_0[c], g7_0[c]), D_PRIOR)) for c in range(M)]

    f0_ge11_cache = {}
    full_ge11 = [w21.BALL_ONE] * M
    for r in odd_ge11:
        rmod = r % M
        arr = [w17.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_ge11_cache[r] = arr
        for c in range(M):
            full_ge11[c] = w21.b_mul(full_ge11[c], arr[c])

    qmod = q % M
    fq = [w17.local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
    full_ge11_q = [w21.b_mul(full_ge11[c], fq[c]) for c in range(M)]

    rest_ge11_cache = {(): full_ge11_q}
    fv_ge11_cache = {}
    fv_57_unw_cache = {(5, 0): g5_0, (7, 0): g7_0}

    def get_ge11_part(odd_items_ge11):
        if not odd_items_ge11:
            return full_ge11_q
        odd_primes = tuple(r for r, _ in odd_items_ge11)
        if odd_primes not in rest_ge11_cache:
            excl = set(odd_primes)
            tvec = list(fq)
            for r in odd_ge11:
                if r not in excl:
                    arr = f0_ge11_cache[r]
                    for c in range(M):
                        tvec[c] = w21.b_mul(tvec[c], arr[c])
            rest_ge11_cache[odd_primes] = tvec
        tab = list(rest_ge11_cache[odd_primes])
        for r, v in odd_items_ge11:
            key_rv = (r, v)
            if key_rv not in fv_ge11_cache:
                rmod = r % M
                fv_ge11_cache[key_rv] = [w17.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
            arr = fv_ge11_cache[key_rv]
            for c in range(M):
                tab[c] = w21.b_mul(tab[c], arr[c])
        return tab

    def tab_case1(d_odd):
        fac = dict(h16.factors(d_odd)) if d_odd > 1 else {}
        ge11_items = tuple(sorted((r, v) for r, v in fac.items() if r >= 11))
        base = get_ge11_part(ge11_items)
        return [w21.b_mul(base[c], f57_joint_1d[c]) for c in range(M)]

    def tab_case2(d_odd):
        fac = dict(h16.factors(d_odd)) if d_odd > 1 else {}
        v5 = fac.get(5, 0)
        v7 = fac.get(7, 0)
        ge11_items = tuple(sorted((r, v) for r, v in fac.items() if r >= 11))
        base = get_ge11_part(ge11_items)
        if (5, v5) not in fv_57_unw_cache:
            fv_57_unw_cache[(5, v5)] = [w17.local_f_1d_ball(5, v5, psi[c][5 % M], F(1)) for c in range(M)]
        if (7, v7) not in fv_57_unw_cache:
            fv_57_unw_cache[(7, v7)] = [w17.local_f_1d_ball(7, v7, psi[c][7 % M], F(1)) for c in range(M)]
        a5 = fv_57_unw_cache[(5, v5)]
        a7 = fv_57_unw_cache[(7, v7)]
        return [w21.b_mul(base[c], w21.b_mul(a5[c], a7[c])) for c in range(M)]

    S_bytes = str(S).encode("ascii")
    B_bytes = str(B).encode("ascii")

    def run_case(tab_builder, d_odd_list, delta_abd, h_odd_map, label_q):
        by_d = defaultdict(list)
        for (a, b, d_odd), w in delta_abd.items():
            if a <= s_max and b <= t_max:
                by_d[d_odd].append((a, b, w))
        total_corr_lo = 0
        n_classes_used = 0
        for d_odd in d_odd_list:
            pts = by_d.get(d_odd)
            if not pts:
                continue
            delta_grid = [[F(0)] * (t_max + 1) for _ in range(s_max + 1)]
            for a, b, w in pts:
                delta_grid[a][b] += w
            for s in range(s_max + 1):
                row_s = delta_grid[s]
                row_sm1 = delta_grid[s - 1] if s > 0 else None
                for t in range(t_max + 1):
                    val = row_s[t]
                    if s > 0:
                        val += row_sm1[t]
                    if t > 0:
                        val += row_s[t - 1]
                    if s > 0 and t > 0:
                        val -= row_sm1[t - 1]
                    row_s[t] = val

            active_st = []
            for s in range(s_max + 1):
                row_s = delta_grid[s]
                for t in range(t_max + 1):
                    d_frac = row_s[t]
                    if d_frac:
                        active_st.append((s, t, (d_frac.numerator * S) // d_frac.denominator))
            if not active_st:
                continue

            tab = tab_builder(d_odd)
            t_re_s = _c_str_array([str(z[0]) for z in tab])
            t_im_s = _c_str_array([str(z[1]) for z in tab])
            t_e_s = _c_str_array([str(z[2]) for z in tab])
            t_m_s = _c_str_array([str((r if r >= 0 else -r) + (im if im >= 0 else -im)) for r, im, _ in tab])

            n_st = len(active_st)
            cell_idxs = (ctypes.c_int32 * n_st)(*[s * (t_max + 1) + t for s, t, _ in active_st])
            out_bufs, out_ptrs = _c_out_bufs(n_st, 128)
            rc = lib.d2p_dot_cached(
                M, n_st, cell_idxs,
                t_re_s, t_im_s, t_e_s, t_m_s,
                S_bytes, B_bytes, out_ptrs,
            )
            require(rc == 0, f"d2p_dot_cached failed on {label_q} d_odd={d_odd}")

            hd = h_odd_map[d_odd]
            h_num, h_den = hd.numerator, hd.denominator
            d_acc = 0
            for idx_k, (s, t, d_lo) in enumerate(active_st):
                m_lo = int(out_bufs[idx_k].value)
                require(d_lo <= m_lo, f"Invalid Model B D2+ {label_q} d_odd={d_odd} ({s},{t}): {d_lo} > {m_lo}")
                lam_num, lam_den = lam_mat[(s, t)]
                d_acc += (lam_num * d_lo * (2 * m_lo - d_lo)) // (lam_den * S)
                n_classes_used += 1
            total_corr_lo += (h_num * d_acc) // h_den
        return total_corr_lo, n_classes_used

    corr_c1, n_cls_c1 = run_case(tab_case1, d_c1, delta_c1, h_c1, f"q={q}:C1")
    corr_c2_raw, n_cls_c2 = run_case(tab_case2, d_c2, delta_c2, h_c2, f"q={q}:C2")
    corr_c2 = (corr_c2_raw * D_PRIOR.numerator) // D_PRIOR.denominator
    return corr_c1 + corr_c2, corr_c1, corr_c2, n_cls_c1, n_cls_c2


def compute_cross_c1c2_hi_S_gmp(lib, bad_c1_by_um, bad_c2_by_um, rho_map):
    if not bad_c1_by_um or not bad_c2_by_um:
        return 0
    d_pows = [F(1)]
    for _ in range(30):
        d_pows.append(d_pows[-1] * D_PRIOR)

    def pack_side(bad_by_um):
        u_list, m_list, off_list, len_list = [], [], [], []
        a_flat, b_flat, w_flat = [], [], []
        for (u, m), ab_map in bad_by_um.items():
            s_map = defaultdict(int)
            for (a, b), w in ab_map.items():
                s_map[(a, b)] += w21.cdiv(w.numerator * B, w.denominator)
            u_list.append(int(u))
            m_list.append(int(m))
            off_list.append(len(a_flat))
            len_list.append(len(s_map))
            for (a, b), wB in s_map.items():
                a_flat.append(a)
                b_flat.append(b)
                w_flat.append(str(wB))
        return u_list, m_list, off_list, len_list, a_flat, b_flat, w_flat

    u1, m1, off1, len1, a1f, b1f, w1f = pack_side(bad_c1_by_um)
    u2, m2, off2, len2, a2f, b2f, w2f = pack_side(bad_c2_by_um)
    maxA = max(max(a1f), max(a2f))
    maxB = max(max(b1f), max(b2f))
    # Require mask fits in uint32? Wait: primes >= 11 and < 97 => bit 96 doesn't fit in uint32!
    # Check bit width!
    # For q=83,89,97, mask_ge11 has bits up to r=89 -> use exact popcount via Python?
    # Wait! We MUST check max mask bit: r < q <= 97, so m1, m2 exceed 32 bits!
    # Good catch! Fall back cleanly to a tiny C helper? No, just pass 2 uint64_t limbs?
    # Even simpler: check max bit length of m1, m2 right here and assert < 32? No, don't assert—use uint64 pair OR pack directly!
    # Actually let's check: primes in [11, 97) are only 21 primes! We can compress them to bits 0..20 (fits in uint32_t!).
    all_bits = 0
    for x in m1:
        all_bits |= x
    for x in m2:
        all_bits |= x
    bit_map = []
    tmp = all_bits
    while tmp:
        lsb = tmp & -tmp
        bit_map.append(lsb.bit_length() - 1)
        tmp ^= lsb
    require(len(bit_map) <= 32, f"Too many distinct primes >= 11 ({len(bit_map)}) for uint32 mask compression")
    def compress_mask(m):
        cm = 0
        for idx, bpos in enumerate(bit_map):
            if (m >> bpos) & 1:
                cm |= (1 << idx)
        return cm

    cm1 = [compress_mask(x) for x in m1]
    cm2 = [compress_mask(x) for x in m2]

    rho_nd = {(ac, bc): (rho_map[(ac, bc)].numerator, rho_map[(ac, bc)].denominator) for ac in range(5) for bc in range(3)}
    rho_cell_flat = []
    for A in range(maxA + 1):
        ac = A if A < 4 else 4
        for Be in range(maxB + 1):
            bc = Be if Be < 2 else 2
            rn, rd = rho_nd[(ac, bc)]
            rho_cell_flat.append(str(w21.cdiv(rn * S, rd * (1 << A) * (3 ** Be))))

    dn_s = [str(dp.numerator) for dp in d_pows]
    dd_s = [str(dp.denominator) for dp in d_pows]
    out_buf = ctypes.create_string_buffer(256)

    n1, n2 = len(u1), len(u2)
    rc = lib.cross_c1c2_hi_exact(
        n1,
        (ctypes.c_uint64 * n1)(*u1),
        (ctypes.c_uint32 * n1)(*cm1),
        (ctypes.c_int32 * n1)(*off1),
        (ctypes.c_int32 * n1)(*len1),
        (ctypes.c_int32 * len(a1f))(*a1f),
        (ctypes.c_int32 * len(b1f))(*b1f),
        _c_str_array(w1f),
        n2,
        (ctypes.c_uint64 * n2)(*u2),
        (ctypes.c_uint32 * n2)(*cm2),
        (ctypes.c_int32 * n2)(*off2),
        (ctypes.c_int32 * n2)(*len2),
        (ctypes.c_int32 * len(a2f))(*a2f),
        (ctypes.c_int32 * len(b2f))(*b2f),
        _c_str_array(w2f),
        maxA, maxB, _c_str_array(rho_cell_flat),
        len(d_pows), _c_str_array(dn_s), _c_str_array(dd_s),
        str(B * B).encode("ascii"),
        out_buf,
    )
    require(rc == 0, "cross_c1c2_hi_exact failed")
    return int(out_buf.value)


def compute_vq_excess_modelb(q, survivors, rho_map):
    """Exact Model B diagonal excess of v_q >= 2 multiset weighting: w_p = v_q * I_p vs I_p."""
    n_surv = len(survivors)
    vq_counts = Counter()
    exc_unif = F(0)
    exc_rho = F(0)
    exc_mb = F(0)
    for p, e, i, a, b, fac, odd_w in survivors:
        vq = v_p(e, q)
        vq_counts[vq] += 1
        if vq >= 2:
            mult = vq * (vq - 1)
            e_no_q = e // (q ** vq)
            p_unif = F(1, e_no_q * (q ** (2 * vq)))
            rho_g = rho_map[(min(a, 4), min(b, 2))]
            exc_unif += mult * p_unif
            exc_rho += mult * rho_g * p_unif
            exc_mb += mult * rho_g * odd_w * p_unif
    return {
        "n_surv": n_surv,
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_vq_ge_2": sum(v for k, v in vq_counts.items() if k >= 2),
        "diag_excess_unif": exc_unif,
        "diag_excess_rho": exc_rho,
        "diag_excess_mb": exc_mb,
    }


def compute_sxs_modelb_dp1_exact_gmp(lib, q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B S x S evaluation via libgmp mpz_t (bit-for-bit identical to W26B-04 & W27A-01)."""
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    vq_counts = Counter()
    by_grad = defaultdict(list)

    all_ge5_primes = set()
    r_pow_cache = {}

    def rpow(r, e):
        key = (r, e)
        v = r_pow_cache.get(key)
        if v is None:
            v = r ** e
            r_pow_cache[key] = v
        return v

    raw_items = []
    for p, e, i, a, b, fac, odd_w in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = v_p(e, q)
        vq_counts[vq] += 1
        d_odd_no_q = 1
        has_57 = 0
        n_ge11 = 0
        odd_list = []
        for r, rv in odd_dict.items():
            all_ge5_primes.add(r)
            d_odd_no_q *= rpow(r, rv)
            if r == 5 or r == 7:
                has_57 = 1
            else:
                n_ge11 += 1
            ga, gb, ma = w21.get_direction_at_prime_power(p, e, r, rv)
            odd_list.append((r, rv, ga, gb, ma))
        raw_items.append((g2, g3, a, b, vq, has_57, n_ge11, d_odd_no_q, odd_list))

    prime_list = sorted(all_ge5_primes)
    require(len(prime_list) <= 64, f"Too many primes >= 5 ({len(prime_list)}) for uint64 mask")
    p_bit = {r: (1 << idx) for idx, r in enumerate(prime_list)}

    for it in raw_items:
        g2, g3, a, b, vq, has_57, n_ge11, d_odd_no_q, odd_list = it
        m = 0
        for r, _, _, _, _ in odd_list:
            m |= p_bit[r]
        by_grad[(g2, g3)].append((a, b, vq, has_57, n_ge11, m, d_odd_no_q, odd_list))

    grad_keys = list(by_grad.keys())
    n_groups = len(grad_keys)

    a_arr, b_arr, vq_arr, h57_arr, ng11_arr, mask_arr, dodd_s = [], [], [], [], [], [], []
    od_off, od_len, od_r, od_v, od_ga, od_gb, od_m = [], [], [], [], [], [], []
    grp_off, grp_len = [], []

    for gk in grad_keys:
        lst = by_grad[gk]
        grp_off.append(len(a_arr))
        grp_len.append(len(lst))
        for a, b, vq, has_57, n_ge11, m, d_odd_no_q, odd_list in lst:
            a_arr.append(a)
            b_arr.append(b)
            vq_arr.append(vq)
            h57_arr.append(has_57)
            ng11_arr.append(n_ge11)
            mask_arr.append(m)
            dodd_s.append(str(d_odd_no_q))
            od_off.append(len(od_r))
            od_len.append(len(odd_list))
            for r, rv, ga, gb, ma in odd_list:
                od_r.append(r)
                od_v.append(rv)
                od_ga.append(ga)
                od_gb.append(gb)
                od_m.append(ma)

    def get_alpha_H(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache:
            alpha_cache[akey] = aff.compute_exact_alpha_for_H(pts2, pts3)
        return len(pts2), len(pts3), alpha_cache[akey]

    gp_an_s = ["0"] * (n_groups * n_groups)
    gp_ad_s = ["1"] * (n_groups * n_groups)
    for i1, (g2, g3) in enumerate(grad_keys):
        for i2 in range(i1, n_groups):
            g2p, g3p = grad_keys[i2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            idx = i1 * n_groups + i2
            gp_an_s[idx] = str(alpha_H.numerator * D0_NUM * sz2 * sz3)
            gp_ad_s[idx] = str(alpha_H.denominator * D0_DEN * 20736)

    max_rho_a, max_rho_b = 4, 2
    rho_n_mat, rho_d_mat = [], []
    for ac in range(max_rho_a + 1):
        for bc in range(max_rho_b + 1):
            rn, rd = rho_int[(ac, bc)]
            rho_n_mat.append(rn)
            rho_d_mat.append(rd)

    max_p2 = 44
    max_p3 = 32
    max_vq2 = 32
    max_dp = 28
    p2_s = [str(1 << k) for k in range(max_p2)]
    p3_s = [str(3 ** k) for k in range(max_p3)]
    qpow_s = [str(q ** k) for k in range(max_vq2)]
    dp_n_s = [str(20 ** k) for k in range(max_dp)]
    dp_d_s = [str(17 ** k) for k in range(max_dp)]

    n_items = len(a_arr)
    n_od = len(od_r)
    out_bufs, out_ptrs = _c_out_bufs(16, 256)
    out_i64 = (ctypes.c_int64 * 4)()

    rc = lib.sxs_eval_all_groups(
        n_items,
        (ctypes.c_int32 * n_items)(*a_arr),
        (ctypes.c_int32 * n_items)(*b_arr),
        (ctypes.c_int32 * n_items)(*vq_arr),
        (ctypes.c_int32 * n_items)(*h57_arr),
        (ctypes.c_int32 * n_items)(*ng11_arr),
        (ctypes.c_uint64 * n_items)(*mask_arr),
        _c_str_array(dodd_s),
        (ctypes.c_int32 * n_items)(*od_off),
        (ctypes.c_int32 * n_items)(*od_len),
        (ctypes.c_int32 * n_od)(*od_r) if n_od else (ctypes.c_int32 * 1)(0),
        (ctypes.c_int32 * n_od)(*od_v) if n_od else (ctypes.c_int32 * 1)(0),
        (ctypes.c_int64 * n_od)(*od_ga) if n_od else (ctypes.c_int64 * 1)(0),
        (ctypes.c_int64 * n_od)(*od_gb) if n_od else (ctypes.c_int64 * 1)(0),
        (ctypes.c_int64 * n_od)(*od_m) if n_od else (ctypes.c_int64 * 1)(0),
        n_groups,
        (ctypes.c_int32 * n_groups)(*grp_off),
        (ctypes.c_int32 * n_groups)(*grp_len),
        _c_str_array(gp_an_s),
        _c_str_array(gp_ad_s),
        max_rho_a, max_rho_b,
        (ctypes.c_int64 * len(rho_n_mat))(*rho_n_mat),
        (ctypes.c_int64 * len(rho_d_mat))(*rho_d_mat),
        max_p2, _c_str_array(p2_s),
        max_p3, _c_str_array(p3_s),
        max_vq2, _c_str_array(qpow_s),
        max_dp, _c_str_array(dp_n_s), _c_str_array(dp_d_s),
        str(S).encode("ascii"),
        out_ptrs, out_i64,
    )
    require(rc == 0, f"sxs_eval_all_groups failed for q={q}")

    vals = [int(b.value) for b in out_bufs]
    n_ge2 = sum(v for k, v in vq_counts.items() if k >= 2)
    n_eq1 = vq_counts.get(1, 0)
    expected_n_off = n_ge2 * (n_ge2 - 1) + 2 * n_ge2 * n_eq1
    require(
        int(out_i64[3]) == expected_n_off,
        f"q={q} n_off_pairs_wp_excess mismatch: {out_i64[3]} != {expected_n_off}",
    )

    return {
        "vq_counts": {str(k): v for k, v in sorted(vq_counts.items())},
        "n_ge2": n_ge2,
        "n_eq1": n_eq1,
        "n_off_pairs_wp_excess": int(out_i64[3]),
        "gen_all_lo_S": vals[0],
        "comb_mb_all_save_lo_S": vals[1],
        "comb_dp1_all_save_lo_S": vals[2],
        "diag_gen_mb_lo_S": vals[3],
        "diag_mb_aff_hi_S": vals[4],
        "diag_dp1_aff_hi_S": vals[5],
        "diag_dp1_rho_lo_S": vals[6],
        "diag_dp1_unif_lo_S": vals[7],
        "off_gen_mb_lo_S": vals[8],
        "off_mb_hi_S": vals[9],
        "off_dp1_hi_S": vals[10],
        "off_dp1_save_over_mb_lo_S": vals[11],
        "diag_wp_excess_dp1_aff_hi_S": vals[12],
        "diag_wp_excess_mb_hi_S": vals[13],
        "off_wp_excess_dp1_hi_S": vals[14],
        "off_wp_excess_mb_hi_S": vals[15],
        "n_off_pairs_dp1_aff_wins": int(out_i64[0]),
        "n_off_pairs_dp1_rho_wins": int(out_i64[1]),
        "n_off_pairs_dir_imp": int(out_i64[2]),
    }


def eval_bound_fn(m2_eff_S, lem_c2, half_q2, w24a04_q_S, w21_q_S, ref30_S=None):
    m2_fr = F(m2_eff_S, S)
    e2_fr = half_q2 * m2_fr
    chg_fr = lem_c2 * e2_fr
    chg_ceil_S = w21.ceil_S_frac(chg_fr)
    diff_vs_w24_S = chg_ceil_S - w24a04_q_S
    diff_vs_w21_S = chg_ceil_S - w21_q_S
    d = {
        "M2_eff": pack_S(m2_eff_S, None, 8),
        "E_e2_upper": pack_frac(e2_fr, None, 6),
        "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24a04_q_S, S), 12),
        "C2_times_E_e2_ceil_S": str(chg_ceil_S),
        "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
        "delta_vs_W24A04_S": str(diff_vs_w24_S),
        "delta_vs_W24A04_dec12": fmt_dec_S(diff_vs_w24_S, S, 12),
        "delta_vs_W24A04_pct": fmt_pct_num(diff_vs_w24_S, w24a04_q_S, 4),
        "delta_vs_W21A02_S": str(diff_vs_w21_S),
        "delta_vs_W21A02_pct": fmt_pct_num(diff_vs_w21_S, w21_q_S, 4),
        "beats_W24A04_ModelB": bool(chg_ceil_S < w24a04_q_S),
        "beats_W21A02_ModelB": bool(chg_ceil_S < w21_q_S),
    }
    if ref30_S is not None:
        diff_30 = chg_ceil_S - ref30_S
        d["delta_vs_30M_S"] = str(diff_30)
        d["delta_vs_30M_dec12"] = fmt_dec_S(diff_30, S, 12)
        d["delta_vs_30M_pct"] = fmt_pct_num(diff_30, ref30_S, 4)
    return d


def run_cutoff_for_q(
    lib, q, cutoff, rho_map, lam_mat, pref_c_cache, psi,
    qw_mb_hi_S, w21_corr_pg_lo_S, w24a04_q_S, w21_q_S,
    lem_c2, half_q2, prior_ps, alpha_cache, h2_cache, h3_cache,
    w26_e30=None, w27_row=None,
):
    t0 = perf_counter()
    print(f"  --- CUTOFF = {cutoff:,d} ---", flush=True)
    (
        delta_c1, h_c1, d_c1,
        delta_c2, h_c2, d_c2,
        bad_c1_by_um, bad_c2_by_um,
        ded_1d, ded_1d_rho, survivors, stats,
    ) = compute_head_modelb_mr(q, M_WHEEL, cutoff, DMAX, rho_map)
    t_enum = perf_counter()
    print(
        f"    [Enum] n_gen={stats['n_gen']:,d}, n_adm={stats['n_adm']:,d}, "
        f"n_bad={stats['n_bad']:,d} (c1={stats['n_bad_c1_coprime35']:,d}, c2={stats['n_bad_c2_div5or7']:,d}), "
        f"n_surv={stats['n_surv']:,d} ({t_enum - t0:.2f}s)",
        flush=True,
    )

    corr_pg_raw_lo, corr_c1_lo, corr_c2_lo, n_cls_c1, n_cls_c2 = compute_pos_gcd_modelb_lo_gmp(
        lib, q, M_WHEEL, psi, prior_ps, d_c1, delta_c1, h_c1, d_c2, delta_c2, h_c2,
        pref_c_cache, lam_mat, S_MAX, T_MAX,
    )
    t_d2 = perf_counter()
    cross_c1c2_hi_S = compute_cross_c1c2_hi_S_gmp(lib, bad_c1_by_um, bad_c2_by_um, rho_map)
    t_cross = perf_counter()
    corr_pg_lo_S = corr_pg_raw_lo - cross_c1c2_hi_S
    require(corr_pg_lo_S >= 0, f"q={q} corr_pg_lo_S < 0")
    print(
        f"    [D2+]  c1={fmt_dec_S(corr_c1_lo, S, 8)}, c2={fmt_dec_S(corr_c2_lo, S, 8)}, "
        f"cross={fmt_dec_S(cross_c1c2_hi_S, S, 8)} => corr_pg_lo={fmt_dec_S(corr_pg_lo_S, S, 8)} "
        f"(d2={t_d2 - t_enum:.2f}s, cross={t_cross - t_d2:.2f}s)",
        flush=True,
    )

    sxs = compute_sxs_modelb_dp1_exact_gmp(lib, q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
    t_sxs = perf_counter()
    print(
        f"    [SxS]  comb_mb_save_lo={fmt_dec_S(sxs['comb_mb_all_save_lo_S'], S, 8)} | "
        f"comb_dp1_save_lo={fmt_dec_S(sxs['comb_dp1_all_save_lo_S'], S, 8)} | "
        f"n_off_wp_exc={sxs['n_off_pairs_wp_excess']:,d} ({t_sxs - t_cross:.2f}s)",
        flush=True,
    )

    vq_info = compute_vq_excess_modelb(q, survivors, rho_map)
    exc_diag_mb_ceil_S = w21.ceil_S_frac(vq_info["diag_excess_mb"])
    exc_diag_dp1_aff_S = sxs["diag_wp_excess_dp1_aff_hi_S"]
    exc_off_dp1_S = sxs["off_wp_excess_dp1_hi_S"]

    q_pg_hi_S = qw_mb_hi_S - corr_pg_lo_S
    require(q_pg_hi_S >= 0, f"q={q} q_pg_hi_S < 0")
    m2_mb_rule_S = q_pg_hi_S - sxs["comb_mb_all_save_lo_S"]
    m2_dp1_rule_S = q_pg_hi_S - sxs["comb_dp1_all_save_lo_S"]
    require(0 <= m2_dp1_rule_S <= m2_mb_rule_S, f"q={q} M2 monotonicity violation")

    m2_ip_S = q_pg_hi_S - sxs["diag_gen_mb_lo_S"] - (sxs["off_gen_mb_lo_S"] - sxs["off_dp1_hi_S"])
    require(m2_ip_S >= 0, f"q={q} m2_ip_S < 0")
    tail_rem_S = m2_ip_S - sxs["off_dp1_hi_S"]
    require(tail_rem_S >= 0, f"q={q} tail_rem_S < 0")

    m2_wp_diag_only_S = m2_ip_S + exc_diag_mb_ceil_S
    m2_wp_mb_diag_plus_off_S = m2_ip_S + exc_diag_mb_ceil_S + exc_off_dp1_S
    m2_wp_dp1_diag_plus_off_S = m2_ip_S + exc_diag_dp1_aff_S + exc_off_dp1_S

    ref30_ip_S = int(w26_e30["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) if (w26_e30 and cutoff != CUTOFF_30M) else None
    ref30_wp_diag_S = int(w26_e30["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) if (w26_e30 and cutoff != CUTOFF_30M) else None
    ref30_wp_mb_off_S = int(w27_row["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) if (w27_row and cutoff != CUTOFF_30M) else None
    ref30_wp_dp1_off_S = int(w27_row["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]) if (w27_row and cutoff != CUTOFF_30M) else None

    b_ip = eval_bound_fn(m2_ip_S, lem_c2, half_q2, w24a04_q_S, w21_q_S, ref30_ip_S)
    b_wp_diag_only = eval_bound_fn(m2_wp_diag_only_S, lem_c2, half_q2, w24a04_q_S, w21_q_S, ref30_wp_diag_S)
    b_wp_mb_off = eval_bound_fn(m2_wp_mb_diag_plus_off_S, lem_c2, half_q2, w24a04_q_S, w21_q_S, ref30_wp_mb_off_S)
    b_wp_dp1_off = eval_bound_fn(m2_wp_dp1_diag_plus_off_S, lem_c2, half_q2, w24a04_q_S, w21_q_S, ref30_wp_dp1_off_S)

    parity_checks = None
    if cutoff == CUTOFF_30M and w26_e30 is not None and w27_row is not None:
        m2_d = w26_e30["m2_decomposition"]
        for k in ("n_gen", "n_adm", "n_bad", "n_bad_c1_coprime35", "n_bad_c2_div5or7", "n_surv"):
            require(stats[k] == int(w26_e30["stats"][k]), f"q={q} 30M stats[{k}] mismatch vs W26B-04")
        require(corr_c1_lo == int(m2_d["corr_c1_lo"]["exact_S"]), f"q={q} 30M corr_c1_lo mismatch")
        require(corr_c2_lo == int(m2_d["corr_c2_lo"]["exact_S"]), f"q={q} 30M corr_c2_lo mismatch")
        require(cross_c1c2_hi_S == int(m2_d["cross_c1c2_hi"]["exact_S"]), f"q={q} 30M cross_c1c2_hi mismatch")
        require(corr_pg_lo_S == int(m2_d["corr_pg_lo"]["exact_S"]), f"q={q} 30M corr_pg_lo mismatch")
        require(sxs["comb_mb_all_save_lo_S"] == int(m2_d["comb_mb_all_save_lo"]["exact_S"]), f"q={q} 30M comb_mb_save mismatch")
        require(sxs["comb_dp1_all_save_lo_S"] == int(m2_d["comb_dp1_all_save_lo"]["exact_S"]), f"q={q} 30M comb_dp1_save mismatch")
        require(sxs["diag_gen_mb_lo_S"] == int(m2_d["diag_gen_mb_lo"]["exact_S"]), f"q={q} 30M diag_gen_mb_lo mismatch")
        require(sxs["diag_dp1_aff_hi_S"] == int(m2_d["diag_dp1_aff_hi"]["exact_S"]), f"q={q} 30M diag_dp1_aff_hi mismatch")
        require(sxs["off_gen_mb_lo_S"] == int(m2_d["off_gen_mb_lo"]["exact_S"]), f"q={q} 30M off_gen_mb_lo mismatch")
        require(sxs["off_dp1_hi_S"] == int(m2_d["off_dp1_hi"]["exact_S"]), f"q={q} 30M off_dp1_hi mismatch")
        require(tail_rem_S == int(m2_d["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"]), f"q={q} 30M tail_rem mismatch")
        require(int(b_ip["C2_times_E_e2_ceil_S"]) == int(w26_e30["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]), f"q={q} 30M I_p mismatch")
        require(int(b_wp_diag_only["C2_times_E_e2_ceil_S"]) == int(w26_e30["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]), f"q={q} 30M diag-only w_p mismatch")

        va = w27_row["vq_analysis"]
        require(vq_info["vq_counts"] == va["vq_counts"], f"q={q} 30M vq_counts mismatch vs W27A-01")
        require(sxs["n_off_pairs_wp_excess"] == int(va["n_off_pairs_wp_excess"]), f"q={q} 30M n_off_pairs mismatch vs W27A-01")
        require(exc_diag_mb_ceil_S == int(va["diag_excess_mb_ceil_S"]), f"q={q} 30M diag_excess_mb_ceil_S mismatch")
        require(exc_diag_dp1_aff_S == int(va["diag_wp_excess_dp1_aff_hi"]["exact_S"]), f"q={q} 30M diag_wp_excess_dp1_aff_hi mismatch")
        require(sxs["diag_wp_excess_mb_hi_S"] == int(va["diag_wp_excess_mb_hi"]["exact_S"]), f"q={q} 30M diag_wp_excess_mb_hi mismatch")
        require(exc_off_dp1_S == int(va["off_excess_dp1_hi"]["exact_S"]), f"q={q} 30M off_excess_dp1_hi mismatch")
        require(sxs["off_wp_excess_mb_hi_S"] == int(va["off_excess_mb_hi"]["exact_S"]), f"q={q} 30M off_excess_mb_hi mismatch")
        require(int(b_wp_mb_off["C2_times_E_e2_ceil_S"]) == int(w27_row["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]), f"q={q} 30M w_p mb_diag+off_dp1 mismatch")
        require(int(b_wp_dp1_off["C2_times_E_e2_ceil_S"]) == int(w27_row["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"]), f"q={q} 30M w_p dp1_diag+off_dp1 mismatch")

        parity_checks = {
            "W26B04_30M_Ip_and_stats": "EXACT_BIT_FOR_BIT_MATCH",
            "W26B04_30M_wp_diag_only": "EXACT_BIT_FOR_BIT_MATCH",
            "W27A01_30M_offdiag_excess": "EXACT_BIT_FOR_BIT_MATCH",
            "W27A01_30M_wp_mb_diag_plus_off_dp1": "EXACT_BIT_FOR_BIT_MATCH",
            "W27A01_30M_wp_dp1_diag_plus_off_dp1": "EXACT_BIT_FOR_BIT_MATCH",
        }
        print(f"    [VERIFY] EXACT BIT-FOR-BIT 30M PARITY WITH W26B-04 AND W27A-01 (q={q})!", flush=True)

    inc_mb_off_vs_diag_S = int(b_wp_mb_off["C2_times_E_e2_ceil_S"]) - int(b_wp_diag_only["C2_times_E_e2_ceil_S"])
    inc_dp1_off_vs_diag_S = int(b_wp_dp1_off["C2_times_E_e2_ceil_S"]) - int(b_wp_diag_only["C2_times_E_e2_ceil_S"])
    print(
        f"    [OUT]  I_p={b_ip['C2_times_E_e2_ceil_dec12']} | "
        f"w_p(diag)={b_wp_diag_only['C2_times_E_e2_ceil_dec12']} | "
        f"w_p(mb+off)={b_wp_mb_off['C2_times_E_e2_ceil_dec12']} (+{inc_mb_off_vs_diag_S}) | "
        f"w_p(dp1+off)={b_wp_dp1_off['C2_times_E_e2_ceil_dec12']}",
        flush=True,
    )

    return {
        "cutoff_e": cutoff,
        "runtime_ms": int((perf_counter() - t0) * 1000),
        "enum_ms": int((t_enum - t0) * 1000),
        "d2p_ms": int((t_d2 - t_enum) * 1000),
        "cross_ms": int((t_cross - t_d2) * 1000),
        "sxs_ms": int((t_sxs - t_cross) * 1000),
        "stats": stats,
        "n_d_odd_c1": len(d_c1),
        "n_d_odd_c2": len(d_c2),
        "n_std_classes_c1": n_cls_c1,
        "n_std_classes_c2": n_cls_c2,
        "ded_1d_floor": pack_S(w21.floor_S_frac(ded_1d), None, 8),
        "ded_1d_rho_floor": pack_S(w21.floor_S_frac(ded_1d_rho), None, 8),
        "vq_analysis": {
            "vq_counts": vq_info["vq_counts"],
            "n_vq_ge_2": vq_info["n_vq_ge_2"],
            "n_ge2": sxs["n_ge2"],
            "n_eq1": sxs["n_eq1"],
            "n_off_pairs_wp_excess": sxs["n_off_pairs_wp_excess"],
            "diag_excess_unif": pack_frac(vq_info["diag_excess_unif"], places=12),
            "diag_excess_rho": pack_frac(vq_info["diag_excess_rho"], places=12),
            "diag_excess_mb": pack_frac(vq_info["diag_excess_mb"], places=12),
            "diag_excess_mb_ceil_S": str(exc_diag_mb_ceil_S),
            "diag_excess_mb_ceil_dec12": fmt_dec_S(exc_diag_mb_ceil_S, S, 12),
            "diag_wp_excess_dp1_aff_hi": pack_S(exc_diag_dp1_aff_S, None, 12),
            "diag_wp_excess_mb_hi": pack_S(sxs["diag_wp_excess_mb_hi_S"], None, 12),
            "off_excess_dp1_hi": pack_S(exc_off_dp1_S, None, 12),
            "off_excess_mb_hi": pack_S(sxs["off_wp_excess_mb_hi_S"], None, 12),
            "total_excess_mb_diag_plus_off_dp1": pack_S(exc_diag_mb_ceil_S + exc_off_dp1_S, None, 12),
            "total_excess_dp1_diag_plus_off": pack_S(exc_diag_dp1_aff_S + exc_off_dp1_S, None, 12),
        },
        "m2_decomposition": {
            "qw_mb_hi": pack_S(qw_mb_hi_S),
            "corr_c1_lo": pack_S(corr_c1_lo),
            "corr_c2_lo": pack_S(corr_c2_lo),
            "cross_c1c2_hi": pack_S(cross_c1c2_hi_S),
            "corr_pg_lo": pack_S(corr_pg_lo_S),
            "d2p_gain_over_w21_5M": pack_S(corr_pg_lo_S - w21_corr_pg_lo_S),
            "q_pg_hi_pre_sxs": pack_S(q_pg_hi_S),
            "comb_mb_all_save_lo": pack_S(sxs["comb_mb_all_save_lo_S"]),
            "comb_dp1_all_save_lo": pack_S(sxs["comb_dp1_all_save_lo_S"]),
            "diag_gen_mb_lo": pack_S(sxs["diag_gen_mb_lo_S"]),
            "diag_mb_aff_hi": pack_S(sxs["diag_mb_aff_hi_S"]),
            "diag_dp1_aff_hi": pack_S(sxs["diag_dp1_aff_hi_S"]),
            "diag_dp1_rho_lo": pack_S(sxs["diag_dp1_rho_lo_S"]),
            "diag_dp1_unif_lo": pack_S(sxs["diag_dp1_unif_lo_S"]),
            "off_gen_mb_lo": pack_S(sxs["off_gen_mb_lo_S"]),
            "off_mb_hi": pack_S(sxs["off_mb_hi_S"]),
            "off_dp1_hi": pack_S(sxs["off_dp1_hi_S"]),
            "off_dp1_save_over_mb_lo": pack_S(sxs["off_dp1_save_over_mb_lo_S"]),
            "tail_rem_e_gt_cutoff_plus_d2rem": pack_S(tail_rem_S),
            "n_off_pairs_dp1_aff_wins": sxs["n_off_pairs_dp1_aff_wins"],
            "n_off_pairs_dp1_rho_wins": sxs["n_off_pairs_dp1_rho_wins"],
            "n_off_pairs_dir_imp": sxs["n_off_pairs_dir_imp"],
        },
        "e2_bounds": {
            "Ip_exact_full_diag_sub": b_ip,
            "wp_diag_only_mb_exact_full_diag_sub": b_wp_diag_only,
            "wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub": b_wp_mb_off,
            "wp_multiset_dp1_diag_plus_off_exact_full_diag_sub": b_wp_dp1_off,
        },
        "wp_offdiag_increment_vs_diag_only": {
            "mb_diag_plus_off_dp1_S": str(inc_mb_off_vs_diag_S),
            "mb_diag_plus_off_dp1_dec12": fmt_dec_S(inc_mb_off_vs_diag_S, S, 12),
            "dp1_diag_plus_off_dp1_S": str(inc_dp1_off_vs_diag_S),
            "dp1_diag_plus_off_dp1_dec12": fmt_dec_S(inc_dp1_off_vs_diag_S, S, 12),
        },
        "parity_checks": parity_checks,
    }


def main():
    t_start = perf_counter()
    print("=" * 104)
    print("WAVE 28B-04: MODEL B-NATIVE 100M CUTOFF EXTENSION FOR q = 83, 89, 97")
    print("Guarantees: 0 floats in math | 0 bare asserts | python3 -O | exact libgmp mpz_t + Python int/Fraction")
    print("=" * 104, flush=True)

    lib = build_gmp_lib()
    print(f"  [GMP] Compiled libgmp exact accelerator in {perf_counter() - t_start:.2f}s", flush=True)

    rho_map, lam_fn, _ = w21.verify_and_build_lambda(RHO_JSON)
    lam_mat = {
        (s, t): (lam_fn(s, t).numerator, lam_fn(s, t).denominator)
        for s in range(S_MAX + 1)
        for t in range(T_MAX + 1)
    }

    w21_j = json.loads(Path(W21A02_JSON).read_text(encoding="utf-8"))
    w24a04_j = json.loads(Path(W24A04_JSON).read_text(encoding="utf-8"))
    w26_j = json.loads(Path(W26B04_JSON).read_text(encoding="utf-8"))
    w27_j = json.loads(Path(W27A01_JSON).read_text(encoding="utf-8"))

    psi, c1, c2 = w17.build_mod_basis_ball([5, 7, 11])
    pref_vecs = w21.build_base_prefix_vectors_ball(psi, c1, c2, S_MAX, T_MAX)
    n_cells = (S_MAX + 1) * (T_MAX + 1)
    all_re, all_im, all_e, all_m = [], [], [], []
    for s in range(S_MAX + 1):
        for t in range(T_MAX + 1):
            vec = pref_vecs[(s, t)]
            for r, im, e in vec:
                all_re.append(str(r))
                all_im.append(str(im))
                all_e.append(str(e))
                all_m.append(str((r if r >= 0 else -r) + (im if im >= 0 else -im)))
    rc_init = lib.d2p_init_pref(
        M_WHEEL, n_cells,
        _c_str_array(all_re), _c_str_array(all_im), _c_str_array(all_e), _c_str_array(all_m),
    )
    require(rc_init == 0, "d2p_init_pref failed")
    pref_c_cache = {}

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    results_by_q = {}

    agg = {
        "w24a04_sum_S": 0,
        "w21a02_sum_S": 0,
        "30m_ip_sum_S": 0,
        "30m_wp_diag_sum_S": 0,
        "30m_wp_mb_off_sum_S": 0,
        "30m_wp_dp1_off_sum_S": 0,
        "30m_tail_rem_sum_S": 0,
        "30m_n_surv_sum": 0,
        "100m_ip_sum_S": 0,
        "100m_wp_diag_sum_S": 0,
        "100m_wp_mb_off_sum_S": 0,
        "100m_wp_dp1_off_sum_S": 0,
        "100m_tail_rem_sum_S": 0,
        "100m_n_surv_sum": 0,
        "100m_off_excess_dp1_sum_S": 0,
        "100m_diag_excess_mb_sum_S": 0,
    }

    for q in QS:
        t_q0 = perf_counter()
        w21_row = next(r for r in w21_j["rows"] if r["q"] == q)
        w24a04_row = next(r for r in w24a04_j["audit_q11_97_exact_ab_rho"]["rows_q29_97"] if r["q"] == q)
        w26_row = w26_j["results_by_q"][str(q)]
        w27_row = w27_j["results_by_q"][str(q)]

        qw_mb_hi_S = int(w21_row["modelb_exact_ball_qw_rho_hi_S"])
        w21_corr_pg_lo_S = int(w21_row["corr_pos_gcd_modelb_lo_S"])
        w21_q_S = int(w21_row["stg_modelb_scf_unif_ceil_S"])
        w24a04_q_S = int(w24a04_row["new_stg_S"])
        require(int(w24a04_row["old_stg_S"]) == w21_q_S, f"q={q} W24A-04 old_stg_S != W21A-02")

        lem_c2 = w22.factorial_lemma_params(q, DELTA, 2)["C_t"]
        half_q2 = F(q * q, 2)
        prior_ps = [r for r in h16.primes_upto(q - 1) if r < q]

        print("\n" + "=" * 104)
        print(
            f"q = {q} | W24A-04: {fmt_dec_S(w24a04_q_S)} ({w24a04_row['new_mode']}) | "
            f"C_2 = {frac_str(lem_c2)}"
        )
        print("=" * 104, flush=True)

        res_30m = run_cutoff_for_q(
            lib, q, CUTOFF_30M, rho_map, lam_mat, pref_c_cache, psi,
            qw_mb_hi_S, w21_corr_pg_lo_S, w24a04_q_S, w21_q_S,
            lem_c2, half_q2, prior_ps, alpha_cache, h2_cache, h3_cache,
            w26_e30=w26_row["extended_30M"], w27_row=w27_row,
        )
        res_100m = run_cutoff_for_q(
            lib, q, CUTOFF_100M, rho_map, lam_mat, pref_c_cache, psi,
            qw_mb_hi_S, w21_corr_pg_lo_S, w24a04_q_S, w21_q_S,
            lem_c2, half_q2, prior_ps, alpha_cache, h2_cache, h3_cache,
            w26_e30=w26_row["extended_30M"], w27_row=w27_row,
        )

        tr30 = int(res_30m["m2_decomposition"]["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"])
        tr100 = int(res_100m["m2_decomposition"]["tail_rem_e_gt_cutoff_plus_d2rem"]["exact_S"])
        ns30 = int(res_30m["stats"]["n_surv"])
        ns100 = int(res_100m["stats"]["n_surv"])

        ip30 = int(res_30m["e2_bounds"]["Ip_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        ip100 = int(res_100m["e2_bounds"]["Ip_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wpd30 = int(res_30m["e2_bounds"]["wp_diag_only_mb_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wpd100 = int(res_100m["e2_bounds"]["wp_diag_only_mb_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wpm30 = int(res_30m["e2_bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wpm100 = int(res_100m["e2_bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wp1_30 = int(res_30m["e2_bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        wp1_100 = int(res_100m["e2_bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])

        agg["w24a04_sum_S"] += w24a04_q_S
        agg["w21a02_sum_S"] += w21_q_S
        agg["30m_ip_sum_S"] += ip30
        agg["30m_wp_diag_sum_S"] += wpd30
        agg["30m_wp_mb_off_sum_S"] += wpm30
        agg["30m_wp_dp1_off_sum_S"] += wp1_30
        agg["30m_tail_rem_sum_S"] += tr30
        agg["30m_n_surv_sum"] += ns30
        agg["100m_ip_sum_S"] += ip100
        agg["100m_wp_diag_sum_S"] += wpd100
        agg["100m_wp_mb_off_sum_S"] += wpm100
        agg["100m_wp_dp1_off_sum_S"] += wp1_100
        agg["100m_tail_rem_sum_S"] += tr100
        agg["100m_n_surv_sum"] += ns100
        agg["100m_off_excess_dp1_sum_S"] += int(res_100m["vq_analysis"]["off_excess_dp1_hi"]["exact_S"])
        agg["100m_diag_excess_mb_sum_S"] += int(res_100m["vq_analysis"]["diag_excess_mb_ceil_S"])

        marginal = {
            "n_surv_30M": ns30,
            "n_surv_100M": ns100,
            "n_surv_added": ns100 - ns30,
            "tail_rem_30M": pack_S(tr30, None, 8),
            "tail_rem_100M": pack_S(tr100, tr30, 8),
            "Ip_30M_vs_100M": pack_S(ip100, ip30, 12),
            "wp_diag_only_30M_vs_100M": pack_S(wpd100, wpd30, 12),
            "wp_mb_diag_plus_off_dp1_30M_vs_100M": pack_S(wpm100, wpm30, 12),
            "wp_dp1_diag_plus_off_dp1_30M_vs_100M": pack_S(wp1_100, wp1_30, 12),
        }

        print(
            f"  [SUMMARY q={q}] n_surv: {ns30:,d} -> {ns100:,d} (+{ns100 - ns30:,d}) | "
            f"tail_rem: {fmt_pct_num(tr100 - tr30, tr30, 4)} | "
            f"I_p 100M: {fmt_dec_S(ip100, S, 12)} ({fmt_pct_num(ip100 - ip30, ip30, 4)} vs 30M, "
            f"{fmt_pct_num(ip100 - w24a04_q_S, w24a04_q_S, 4)} vs W24A-04) | "
            f"w_p(mb+off) 100M: {fmt_dec_S(wpm100, S, 12)} ({fmt_pct_num(wpm100 - wpm30, wpm30, 4)} vs 30M, "
            f"{fmt_pct_num(wpm100 - w24a04_q_S, w24a04_q_S, 4)} vs W24A-04)",
            flush=True,
        )

        results_by_q[str(q)] = {
            "q": q,
            "runtime_ms": int((perf_counter() - t_q0) * 1000),
            "C_2": pack_frac(lem_c2, places=12),
            "half_q2": frac_str(half_q2),
            "baselines": {
                "W21A02_ModelB_S": str(w21_q_S),
                "W21A02_ModelB_dec12": fmt_dec_S(w21_q_S, S, 12),
                "W24A04_ModelB_S": str(w24a04_q_S),
                "W24A04_ModelB_dec12": fmt_dec_S(w24a04_q_S, S, 12),
                "W24A04_new_mode": w24a04_row["new_mode"],
            },
            "verified_30M": res_30m,
            "extended_100M": res_100m,
            "marginal_100M_minus_30M": marginal,
        }

    w27_inc_sum = agg["30m_wp_mb_off_sum_S"] - agg["30m_wp_diag_sum_S"]
    require(
        w27_inc_sum == int(w27_j["aggregate_q83_89_97"]["increment_wp_mb_off_vs_W26B04_diag_only_sum_S"]),
        "Aggregate 30M W27A-01 off-diag increment mismatch!",
    )
    require(w27_inc_sum == 25435863897349559555, "Aggregate 30M W27A-01 off-diag increment != 25435863897349559555!")

    inc_100m_mb_off = agg["100m_wp_mb_off_sum_S"] - agg["100m_wp_diag_sum_S"]
    inc_100m_dp1_off = agg["100m_wp_dp1_off_sum_S"] - agg["100m_wp_diag_sum_S"]

    aggregate_out = {
        "n_surv_30M_sum": agg["30m_n_surv_sum"],
        "n_surv_100M_sum": agg["100m_n_surv_sum"],
        "n_surv_added_sum": agg["100m_n_surv_sum"] - agg["30m_n_surv_sum"],
        "W21A02_ModelB_sum": pack_S(agg["w21a02_sum_S"], None, 12),
        "W24A04_ModelB_sum": pack_S(agg["w24a04_sum_S"], None, 12),
        "tail_rem_30M_sum": pack_S(agg["30m_tail_rem_sum_S"], None, 8),
        "tail_rem_100M_sum": pack_S(agg["100m_tail_rem_sum_S"], agg["30m_tail_rem_sum_S"], 8),
        "Ip_30M_sum": pack_S(agg["30m_ip_sum_S"], agg["w24a04_sum_S"], 12),
        "Ip_100M_sum": pack_S(agg["100m_ip_sum_S"], agg["30m_ip_sum_S"], 12),
        "Ip_100M_vs_W24A04_sum": pack_S(agg["100m_ip_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_diag_only_30M_sum": pack_S(agg["30m_wp_diag_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_diag_only_100M_sum": pack_S(agg["100m_wp_diag_sum_S"], agg["30m_wp_diag_sum_S"], 12),
        "wp_diag_only_100M_vs_W24A04_sum": pack_S(agg["100m_wp_diag_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_mb_diag_plus_off_dp1_30M_sum": pack_S(agg["30m_wp_mb_off_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_mb_diag_plus_off_dp1_100M_sum": pack_S(agg["100m_wp_mb_off_sum_S"], agg["30m_wp_mb_off_sum_S"], 12),
        "wp_mb_diag_plus_off_dp1_100M_vs_W24A04_sum": pack_S(agg["100m_wp_mb_off_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_dp1_diag_plus_off_dp1_30M_sum": pack_S(agg["30m_wp_dp1_off_sum_S"], agg["w24a04_sum_S"], 12),
        "wp_dp1_diag_plus_off_dp1_100M_sum": pack_S(agg["100m_wp_dp1_off_sum_S"], agg["30m_wp_dp1_off_sum_S"], 12),
        "wp_dp1_diag_plus_off_dp1_100M_vs_W24A04_sum": pack_S(agg["100m_wp_dp1_off_sum_S"], agg["w24a04_sum_S"], 12),
        "offdiag_increment_30M_mb_plus_off_vs_diag_only": pack_S(w27_inc_sum, None, 12),
        "offdiag_increment_100M_mb_plus_off_vs_diag_only": pack_S(inc_100m_mb_off, w27_inc_sum, 12),
        "offdiag_increment_100M_dp1_plus_off_vs_diag_only": pack_S(inc_100m_dp1_off, None, 12),
        "sum_100M_diag_excess_mb_ceil_S": str(agg["100m_diag_excess_mb_sum_S"]),
        "sum_100M_off_excess_dp1_hi_S": str(agg["100m_off_excess_dp1_sum_S"]),
    }

    total_ms = int((perf_counter() - t_start) * 1000)
    script_path = Path(__file__).resolve()
    json_path = OUT_DIR / "w28b04_q83_89_97_modelb_100m_results.json"

    payload = {
        "wave": "28B-04",
        "title": "Model B-Native 100M Cutoff Extension for q = 83, 89, 97 (Joint D_{5,7}=20/17, full S x S off-diag)",
        "arithmetic": "Exact int / fractions.Fraction + libgmp mpz_t (0 floats in math, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "qs": list(QS),
            "cutoff_baseline_e": CUTOFF_30M,
            "cutoff_extended_e": CUTOFF_100M,
            "D_prior": frac_str(D_PRIOR),
            "D0": frac_str(D0),
            "delta": frac_str(DELTA),
            "M_wheel": M_WHEEL,
            "Dmax": DMAX,
            "S_max": S_MAX,
            "T_max": T_MAX,
            "S": str(S),
            "B": str(B),
            "MR_limit": str(MR_LIMIT),
            "MR_bases": list(MR_BASES),
        },
        "references": {
            "w26b04_results_json": W26B04_JSON,
            "w26b04_results_sha256": sha256_file(W26B04_JSON),
            "w27a01_results_json": W27A01_JSON,
            "w27a01_results_sha256": sha256_file(W27A01_JSON),
            "w21a02_results_json": W21A02_JSON,
            "w24a04_results_json": W24A04_JSON,
        },
        "parity_summary": {
            "W26B04_30M_exact_parity": "EXACT_BIT_FOR_BIT_MATCH_ALL_QS",
            "W27A01_30M_offdiag_exact_parity": "EXACT_BIT_FOR_BIT_MATCH_ALL_QS",
            "W27A01_30M_offdiag_increment_sum_S": str(w27_inc_sum),
        },
        "results_by_q": results_by_q,
        "aggregate_q83_89_97": aggregate_out,
        "off_diag_scope_note": (
            "Full exact S x S off-diagonal (v_q1*v_q2 - 1) multiset excess is computed directly "
            "for ALL survivors with e <= 100,000,000 (both diag_mb+off_dp1 and diag_dp1+off_dp1). "
            "Tail region e > 100,000,000 multiset v_q >= 2 excess is NOT included in the head-only "
            "multiset excess term, identical in scope to W26B-04 and W27A-01."
        ),
        "script_sha256": sha256_file(script_path),
    }

    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    json_sha = sha256_file(json_path)

    print("\n" + "=" * 104)
    print(f"AGGREGATE (q = 83, 89, 97) | Total runtime: {total_ms} ms")
    print(f"  n_surv:                     {agg['30m_n_surv_sum']:,d} -> {agg['100m_n_surv_sum']:,d} (+{agg['100m_n_surv_sum'] - agg['30m_n_surv_sum']:,d})")
    print(f"  tail_rem:                   {fmt_dec_S(agg['30m_tail_rem_sum_S'], S, 8)} -> {fmt_dec_S(agg['100m_tail_rem_sum_S'], S, 8)} ({fmt_pct_num(agg['100m_tail_rem_sum_S'] - agg['30m_tail_rem_sum_S'], agg['30m_tail_rem_sum_S'], 4)})")
    print(f"  W24A-04 Model B sum:        {fmt_dec_S(agg['w24a04_sum_S'], S, 12)} (S={agg['w24a04_sum_S']})")
    print(f"  I_p 30M -> 100M:            {fmt_dec_S(agg['30m_ip_sum_S'], S, 12)} -> {fmt_dec_S(agg['100m_ip_sum_S'], S, 12)} ({fmt_pct_num(agg['100m_ip_sum_S'] - agg['30m_ip_sum_S'], agg['30m_ip_sum_S'], 4)} vs 30M, {fmt_pct_num(agg['100m_ip_sum_S'] - agg['w24a04_sum_S'], agg['w24a04_sum_S'], 4)} vs W24A-04)")
    print(f"  w_p diag-only 30M -> 100M:  {fmt_dec_S(agg['30m_wp_diag_sum_S'], S, 12)} -> {fmt_dec_S(agg['100m_wp_diag_sum_S'], S, 12)} ({fmt_pct_num(agg['100m_wp_diag_sum_S'] - agg['30m_wp_diag_sum_S'], agg['30m_wp_diag_sum_S'], 4)} vs 30M, {fmt_pct_num(agg['100m_wp_diag_sum_S'] - agg['w24a04_sum_S'], agg['w24a04_sum_S'], 4)} vs W24A-04)")
    print(f"  w_p mb+off_dp1 30M -> 100M: {fmt_dec_S(agg['30m_wp_mb_off_sum_S'], S, 12)} -> {fmt_dec_S(agg['100m_wp_mb_off_sum_S'], S, 12)} ({fmt_pct_num(agg['100m_wp_mb_off_sum_S'] - agg['30m_wp_mb_off_sum_S'], agg['30m_wp_mb_off_sum_S'], 4)} vs 30M, {fmt_pct_num(agg['100m_wp_mb_off_sum_S'] - agg['w24a04_sum_S'], agg['w24a04_sum_S'], 4)} vs W24A-04)")
    print(f"  w_p dp1+off_dp1 30M ->100M: {fmt_dec_S(agg['30m_wp_dp1_off_sum_S'], S, 12)} -> {fmt_dec_S(agg['100m_wp_dp1_off_sum_S'], S, 12)} ({fmt_pct_num(agg['100m_wp_dp1_off_sum_S'] - agg['30m_wp_dp1_off_sum_S'], agg['30m_wp_dp1_off_sum_S'], 4)} vs 30M, {fmt_pct_num(agg['100m_wp_dp1_off_sum_S'] - agg['w24a04_sum_S'], agg['w24a04_sum_S'], 4)} vs W24A-04)")
    print(f"  off-diag inc (mb+off):      30M=+{w27_inc_sum} | 100M=+{inc_100m_mb_off} ({fmt_pct_num(inc_100m_mb_off - w27_inc_sum, w27_inc_sum, 4)})")
    print(f"  Script SHA-256:             {payload['script_sha256']}")
    print(f"  JSON SHA-256:               {json_sha}")
    print("=" * 104, flush=True)


if __name__ == "__main__":
    main()
