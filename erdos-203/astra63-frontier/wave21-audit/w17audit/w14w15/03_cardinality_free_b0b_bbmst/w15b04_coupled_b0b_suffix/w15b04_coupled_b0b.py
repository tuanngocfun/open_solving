#!/usr/bin/env python3
"""W15B-04: EXACT coupled all-248,832-orbit, all-affine-coset rho_exact(A, B) & Pierpont residual on B0b.

For every canonical translation orbit t in B0b (248,832 orbits on (Z/144Z)^2)
and EVERY affine line (coset) L = L_2(A, d2, c2) x L_3(B, d3, c3)
  (A in {0..4}, primitive d2 mod 2^A, c2 in Z/2^A Z  -> 511 2-adic cosets;
   B in {0..2}, primitive d3 mod 3^B, c3 in Z/3^B Z  -> 121 3-adic cosets):

    rho_exact(A, B) = max_t max_{L of type (A,B)} (|S(t) ∩ L| / |L|) / (|S(t)| / 20736)

Note on translation invariance:
  Translating (t, L_0 + c) by the unique h in Gamma mapping t to its canonical
  orbit representative t_0 sends L_0 + c to L_0 + (c + h). Therefore maximizing over
  all (t, affine line L) is 100% EQUIVALENT to maximizing over all 248,832 canonical
  representatives t_0 and ALL affine cosets L_0 + c (NOT just c = 0!).

Zero bare asserts, zero float64 in exact calculations/comparisons (all comparisons use
exact integer cross-multiplication and fractions.Fraction). A two-pass C kernel accelerated
by exact alpha_exact(A, B) lower-bound pruning runs the full sweep; pure Python
independently verifies every single winning witness directly against base_verify.grid(p).
"""
import ctypes
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as F
from math import gcd, prod

CODEX_DIR = "/working_dir/c_05ebc1c45a6b7b9d/artifacts/codex_wave14_research"
W15A_DIR = "/working_dir/c_ae1a4b206f86aab7"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

sys.path.insert(0, CODEX_DIR)
sys.path.insert(0, W15A_DIR)

from base_verify import P, M, grid, closure, require
from trackA_bonf2 import exponent_bucket_kernel

CRT_TO_IDX = [0] * (256 * 81)
for k in range(M):
    k2, k3 = k % 16, k % 9
    for l in range(M):
        l2, l3 = l % 16, l % 9
        CRT_TO_IDX[(k2 * 16 + l2) * 81 + (k3 * 9 + l3)] = k * M + l


def prim_dirs(prime, exp):
    if exp == 0:
        return [(0, 0)]
    mod = prime ** exp
    return [(1, v) for v in range(mod)] + [(u, 1) for u in range(0, mod, prime)]


def build_cosets():
    """Build all 511 2-adic cosets and all 121 3-adic cosets with direction index mappings."""
    # 2-adic: 46 directions -> 511 cosets
    d2_meta = []  # (A, d2)
    l2_coset_pts = []
    l2_coset_meta = []  # (dir_idx, A, d2, c2, size)
    for A in range(5):
        mod2 = 2 ** A
        for d2 in prim_dirs(2, A):
            d_idx = len(d2_meta)
            d2_meta.append((A, d2))
            for c2 in range(mod2):
                pts = [k2 * 16 + l2 for k2 in range(16) for l2 in range(16)
                       if mod2 == 1 or (d2[0] * k2 + d2[1] * l2) % mod2 == c2]
                l2_coset_pts.append(pts)
                l2_coset_meta.append((d_idx, A, d2, c2, len(pts)))

    # 3-adic: 17 directions -> 121 cosets
    d3_meta = []  # (B, d3)
    l3_coset_pts = []
    l3_coset_meta = []  # (dir_idx, B, d3, c3, size)
    for B in range(3):
        mod3 = 3 ** B
        for d3 in prim_dirs(3, B):
            d_idx = len(d3_meta)
            d3_meta.append((B, d3))
            for c3 in range(mod3):
                pts = [k3 * 9 + l3 for k3 in range(9) for l3 in range(9)
                       if mod3 == 1 or (d3[0] * k3 + d3[1] * l3) % mod3 == c3]
                l3_coset_pts.append(pts)
                l3_coset_meta.append((d_idx, B, d3, c3, len(pts)))

    require(len(d2_meta) == 46 and len(l2_coset_meta) == 511, "2-adic coset count mismatch")
    require(len(d3_meta) == 17 and len(l3_coset_meta) == 121, "3-adic coset count mismatch")
    return d2_meta, l2_coset_pts, l2_coset_meta, d3_meta, l3_coset_pts, l3_coset_meta


def build_orbits_crt():
    G = {p: grid(p) for p in P}
    G_crt = {p: tuple(G[p][idx] for idx in CRT_TO_IDX) for p in P}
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
            require(coset <= remaining, "invalid coset partition")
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
    require(n_orbits * prod(sizes) == prod(len(closure(p)) for p in P), "orbit count mismatch")
    require(prod(sizes) * len(H) == M * M, "stabilizer mismatch")
    require(n_orbits == 248832 and len(H) == 1, f"unexpected orbits={n_orbits}, stab={len(H)}")
    return R, masks_crt, G_crt


C_SOURCE = r"""
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define NP 8
#define N2 256
#define NTOT 20736
#define FULL_HI ((1ULL << 17) - 1ULL)

#define ND2 46
#define ND3 17
#define NC2 511
#define NC3 121

static int n_reps[NP];
static uint64_t *m_lo[NP];
static uint64_t *m_hi[NP];

// Precomputed 3-adic coset masks for B=2 (108 cosets: indices 13..120 in l3_coset_meta)
// We store them hierarchically by d3 mod 9 (12 directions x 9 cosets = 108).
static uint64_t b2_lo[12][9];
static uint64_t b2_hi[12][9];
// Mapping: for each B=1 coset (4 dirs x 3 cosets = 12), which (d3_b2, c3_b2[3]) union to it
static int b1_src_dir[4];
static int b1_src_c[4][3][3]; // [d1_idx][c1][m] -> c2 in 0..8

// Precomputed 2-adic cosets for A=4 (24 dirs x 16 cosets = 384), each of size 16!
static uint8_t a4_pts[24][16][16];
// Mapping for A=3,2,1,0: each dir_A splits each coset c into 2 cosets of dir_{A+1}
static int a_parent_child_dir[ND2]; // for A < 4, index of child dir in A+1
static int a_c2_step[ND2];          // coset c maps to (c, c + step)
static int a_dir_A[ND2];
static int a_dir_nC[ND2];
static int a_dir_off[ND2];          // starting index in [0..NC2-1]
static int a_dir_size[ND2];         // 2^(8-A)

static int b_dir_B[ND3];
static int b_dir_nC[ND3];
static int b_dir_off[ND3];          // starting index in [0..NC3-1]
static int b_dir_size[ND3];         // 3^(4-B)

// Exact per-bucket best ratio: rho = (h / s_cnt) * (20736 / L_size) = (h * scale) / s_cnt
// Store num = h * scale, den = s_cnt for exact integer comparison across all (A,B)!
static int64_t b_best_num[5][3];
static int64_t b_best_den[5][3];
static int b_best_info[5][3][3];   // (di, dj, hit) -> wait store c2, c3 too!
static int b_best_c[5][3][2];      // (c2, c3)
static int b_best_rep[5][3][NP];

// Exact alpha_exact(A, B) upper bound: alpha_num[A][B] / alpha_den[A][B]
// An orbit with s_cnt can beat b_best[A][B] ONLY if:
//   (alpha_num / alpha_den) * 20736 / s_cnt > b_best_num / b_best_den
//   <=> alpha_num * 20736 * b_best_den > b_best_num * alpha_den * s_cnt
static int64_t alpha_num[5][3];
static int64_t alpha_den[5][3];

static int mode_pass = 1; // 1 = scan s_cnt <= pass1_lim, 2 = full exact pruned sweep
static int pass1_lim = 9100;
static uint64_t orbits_seen = 0;
static uint64_t orbits_evaluated = 0;
static int min_surv = NTOT + 1;
static int worst_rep[NP];

static void eval_orbit(const uint64_t *s_lo, const uint64_t *s_hi, int s_cnt, const int *cur_rep) {
    // Check which buckets (A, B) are NOT pruned for this s_cnt
    int need_B[3] = {0, 0, 0};
    int need_AB[5][3];
    int any_need = 0;
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            if (A == 0 && B == 0) {
                need_AB[A][B] = 0; // identically rho = 1
                continue;
            }
            if (mode_pass == 1) {
                need_AB[A][B] = 1;
            } else {
                // Exact pruning: can (alpha_exact * 20736) / s_cnt beat b_best?
                __int128 lhs = (__int128)alpha_num[A][B] * 20736 * (__int128)b_best_den[A][B];
                __int128 rhs = (__int128)b_best_num[A][B] * (__int128)alpha_den[A][B] * (__int128)s_cnt;
                need_AB[A][B] = (lhs > rhs) ? 1 : 0;
            }
            if (need_AB[A][B]) {
                need_B[B] = 1;
                any_need = 1;
            }
        }
    }
    if (!any_need) return;
    orbits_evaluated++;

    // Build 3-adic coset counts per i2 ONLY for needed B
    // For B=2: 12 dirs x 9 cosets = 108; B=1: 4 dirs x 3 cosets = 12; B=0: 1 coset
    uint16_t c3_b2[12][9][N2];
    uint16_t c3_b1[4][3][N2];
    uint16_t c3_b0[N2];

    if (need_B[2] || need_B[1]) {
        for (int d = 0; d < 12; d++) {
            for (int c = 0; c < 9; c++) {
                uint64_t ml = b2_lo[d][c], mh = b2_hi[d][c];
                for (int i2 = 0; i2 < N2; i2++) {
                    c3_b2[d][c][i2] = (uint16_t)(__builtin_popcountll(s_lo[i2] & ml) +
                                                 __builtin_popcountll(s_hi[i2] & mh));
                }
            }
        }
        if (need_B[1]) {
            for (int d1 = 0; d1 < 4; d1++) {
                int ds = b1_src_dir[d1];
                for (int c1 = 0; c1 < 3; c1++) {
                    int m0 = b1_src_c[d1][c1][0];
                    int m1 = b1_src_c[d1][c1][1];
                    int m2 = b1_src_c[d1][c1][2];
                    for (int i2 = 0; i2 < N2; i2++) {
                        c3_b1[d1][c1][i2] = c3_b2[ds][m0][i2] + c3_b2[ds][m1][i2] + c3_b2[ds][m2][i2];
                    }
                }
            }
        }
    }
    if (need_B[0]) {
        for (int i2 = 0; i2 < N2; i2++) {
            c3_b0[i2] = (uint16_t)(__builtin_popcountll(s_lo[i2]) + __builtin_popcountll(s_hi[i2]));
        }
    }

    // For each 3-adic coset j in [0..NC3-1], sum hierarchically over A=4 -> 3 -> 2 -> 1 -> 0!
    // Pre-sum array for A=0..4 cosets: a_sum[NC2] (max value <= 20736, fits uint16_t).
    uint16_t a_sum[NC2];
    int64_t pow2[5] = {1, 2, 4, 8, 16};
    int64_t pow3[3] = {1, 3, 9};

    for (int dj = 0; dj < ND3; dj++) {
        int B = b_dir_B[dj];
        if (!need_B[B]) continue;
        // Find max A needed for this B
        int need_this_B = 0;
        for (int A = 0; A < 5; A++) {
            if (need_AB[A][B]) { need_this_B = 1; break; }
        }
        if (!need_this_B) continue;

        int nC3 = b_dir_nC[dj];
        int base_j = b_dir_off[dj];
        for (int c3 = 0; c3 < nC3; c3++) {
            const uint16_t *vec;
            if (B == 0) {
                vec = c3_b0;
            } else if (B == 1) {
                vec = c3_b1[dj - 1][c3];
            } else {
                vec = c3_b2[dj - 5][c3];
            }

            // Compute A=4 cosets (indices 127..510, 24 dirs x 16 cosets)
            int off4 = 127;
            for (int d4 = 0; d4 < 24; d4++) {
                for (int c4 = 0; c4 < 16; c4++) {
                    uint16_t s = 0;
                    const uint8_t *pts = a4_pts[d4][c4];
                    for (int t = 0; t < 16; t++) s += vec[pts[t]];
                    a_sum[off4 + d4 * 16 + c4] = s;
                }
            }
            // Check A=4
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
                int64_t num = (int64_t)max_h * scale;
                if (num * b_best_den[4][B] > b_best_num[4][B] * (int64_t)s_cnt) {
                    b_best_num[4][B] = num;
                    b_best_den[4][B] = s_cnt;
                    b_best_info[4][B][0] = max_di;
                    b_best_info[4][B][1] = dj;
                    b_best_info[4][B][2] = max_h;
                    b_best_c[4][B][0] = max_c2;
                    b_best_c[4][B][1] = c3;
                    for (int m = 0; m < NP; m++) b_best_rep[4][B][m] = cur_rep[m];
                }
            }
            // Roll up A=3, 2, 1, 0
            for (int di = 21; di >= 0; di--) {
                int A = a_dir_A[di];
                int ch = a_parent_child_dir[di];
                int ch_off = a_dir_off[ch];
                int off = a_dir_off[di];
                int nC = a_dir_nC[di];
                int step = a_c2_step[di];
                for (int c2 = 0; c2 < nC; c2++) {
                    a_sum[off + c2] = a_sum[ch_off + c2] + a_sum[ch_off + c2 + step];
                }
                if (need_AB[A][B]) {
                    int64_t scale = pow2[A] * pow3[B];
                    int max_h = -1, max_c2 = -1;
                    for (int c2 = 0; c2 < nC; c2++) {
                        int h = a_sum[off + c2];
                        if (h > max_h) { max_h = h; max_c2 = c2; }
                    }
                    int64_t num = (int64_t)max_h * scale;
                    if (num * b_best_den[A][B] > b_best_num[A][B] * (int64_t)s_cnt) {
                        b_best_num[A][B] = num;
                        b_best_den[A][B] = s_cnt;
                        b_best_info[A][B][0] = di;
                        b_best_info[A][B][1] = dj;
                        b_best_info[A][B][2] = max_h;
                        b_best_c[A][B][0] = max_c2;
                        b_best_c[A][B][1] = c3;
                        for (int m = 0; m < NP; m++) b_best_rep[A][B][m] = cur_rep[m];
                    }
                }
            }
        }
    }
}

static void rec(int k, const uint64_t *u_lo, const uint64_t *u_hi, int *cur_rep) {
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
        orbits_seen++;
        if (s_cnt < min_surv) {
            min_surv = s_cnt;
            for (int i = 0; i < NP; i++) worst_rep[i] = cur_rep[i];
        }
        if (mode_pass == 1 && s_cnt > pass1_lim) return;
        eval_orbit(s_lo, s_hi, s_cnt, cur_rep);
        return;
    }
    uint64_t nu_lo[N2], nu_hi[N2];
    for (int r = 0; r < n_reps[k]; r++) {
        const uint64_t *ml = m_lo[k] + (size_t)r * N2;
        const uint64_t *mh = m_hi[k] + (size_t)r * N2;
        for (int i2 = 0; i2 < N2; i2++) {
            nu_lo[i2] = u_lo[i2] | ml[i2];
            nu_hi[i2] = u_hi[i2] | mh[i2];
        }
        cur_rep[k] = r;
        rec(k + 1, nu_lo, nu_hi, cur_rep);
    }
}

int solve_all_cosets(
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
    const int *a_dir_size_in,
    const int *b_dir_B_in,
    const int *b_dir_nC_in,
    const int *b_dir_off_in,
    const int *b_dir_size_in,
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
        n_reps[k] = reps_in[k];
        m_lo[k] = (uint64_t *)(all_lo + offset);
        m_hi[k] = (uint64_t *)(all_hi + offset);
        offset += (size_t)n_reps[k] * N2;
    }
    for (int d = 0; d < 12; d++) {
        for (int c = 0; c < 9; c++) {
            b2_lo[d][c] = b2_lo_in[d * 9 + c];
            b2_hi[d][c] = b2_hi_in[d * 9 + c];
        }
    }
    for (int d1 = 0; d1 < 4; d1++) {
        b1_src_dir[d1] = b1_src_dir_in[d1];
        for (int c1 = 0; c1 < 3; c1++)
            for (int m = 0; m < 3; m++)
                b1_src_c[d1][c1][m] = b1_src_c_in[(d1 * 3 + c1) * 3 + m];
    }
    for (int d4 = 0; d4 < 24; d4++)
        for (int c4 = 0; c4 < 16; c4++)
            for (int t = 0; t < 16; t++)
                a4_pts[d4][c4][t] = a4_pts_in[(d4 * 16 + c4) * 16 + t];
    for (int i = 0; i < ND2; i++) {
        a_parent_child_dir[i] = a_parent_child_dir_in[i];
        a_c2_step[i] = a_c2_step_in[i];
        a_dir_A[i] = a_dir_A_in[i];
        a_dir_nC[i] = a_dir_nC_in[i];
        a_dir_off[i] = a_dir_off_in[i];
        a_dir_size[i] = a_dir_size_in[i];
    }
    for (int j = 0; j < ND3; j++) {
        b_dir_B[j] = b_dir_B_in[j];
        b_dir_nC[j] = b_dir_nC_in[j];
        b_dir_off[j] = b_dir_off_in[j];
        b_dir_size[j] = b_dir_size_in[j];
    }
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            alpha_num[A][B] = alpha_num_in[A * 3 + B];
            alpha_den[A][B] = alpha_den_in[A * 3 + B];
            b_best_num[A][B] = (A == 0 && B == 0) ? 1 : -1;
            b_best_den[A][B] = 1;
        }
    }

    // Pass 1: warm-start exact lower bounds from worst orbits (s_cnt <= p1_lim)
    mode_pass = 1;
    pass1_lim = p1_lim;
    orbits_seen = 0;
    orbits_evaluated = 0;
    min_surv = NTOT + 1;
    uint64_t u0_lo[N2] = {0}, u0_hi[N2] = {0};
    int cur_rep[NP] = {0};
    rec(0, u0_lo, u0_hi, cur_rep);
    uint64_t p1_eval = orbits_evaluated;

    // Pass 2: 100% EXACT pruned sweep over ALL 248,832 orbits
    mode_pass = 2;
    orbits_seen = 0;
    orbits_evaluated = 0;
    rec(0, u0_lo, u0_hi, cur_rep);
    uint64_t p2_eval = orbits_evaluated;

    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            int idx = A * 3 + B;
            out_num[idx] = b_best_num[A][B];
            out_den[idx] = b_best_den[A][B];
            out_info[idx * 3 + 0] = b_best_info[A][B][0];
            out_info[idx * 3 + 1] = b_best_info[A][B][1];
            out_info[idx * 3 + 2] = b_best_info[A][B][2];
            out_c[idx * 2 + 0] = b_best_c[A][B][0];
            out_c[idx * 2 + 1] = b_best_c[A][B][1];
            for (int k = 0; k < NP; k++) out_rep[idx * NP + k] = b_best_rep[A][B][k];
        }
    }
    out_stats[0] = orbits_seen;
    out_stats[1] = p1_eval;
    out_stats[2] = p2_eval;
    out_stats[3] = (uint64_t)min_surv;
    return 0;
}
"""


def compile_kernel():
    c_path = os.path.join(OUT_DIR, "coupled_b0b_cosets.c")
    so_path = os.path.join(OUT_DIR, "coupled_b0b_cosets.so")
    with open(c_path, "w") as f:
        f.write(C_SOURCE)
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-shared", "-fPIC", c_path, "-o", so_path],
        check=True,
    )
    return so_path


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
    require(raw == F(63, 4), f"raw mismatch: {raw}")
    return total


def verify_witness_pure_python(G_crt, targets, A, d2, c2, B, d3, c3):
    """Independently compute (|S(t) ∩ L|, |S(t)|, |L|) directly from G_crt in pure Python."""
    mod2 = 2 ** A
    mod3 = 3 ** B
    l2_set = {k2 * 16 + l2 for k2 in range(16) for l2 in range(16)
              if mod2 == 1 or (d2[0] * k2 + d2[1] * l2) % mod2 == c2}
    l3_set = {k3 * 9 + l3 for k3 in range(9) for l3 in range(9)
              if mod3 == 1 or (d3[0] * k3 + d3[1] * l3) % mod3 == c3}
    Lsz = len(l2_set) * len(l3_set)
    require(Lsz == 20736 // (mod2 * mod3), "L size mismatch")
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


def main():
    t0 = time.time()
    print("=== W15B-04: EXACT Coupled All-248,832-Orbit, All-Affine-Coset B0b Solver ===")
    R, masks_crt, G_crt = build_orbits_crt()
    d2_meta, l2_coset_pts, l2_coset_meta, d3_meta, l3_coset_pts, l3_coset_meta = build_cosets()

    # Build hierarchical mappings for 2-adic directions
    d2_lookup = {d2_meta[i]: i for i in range(len(d2_meta))}
    a_parent_child_dir = [0] * 46
    a_c2_step = [0] * 46
    a_dir_A = [0] * 46
    a_dir_nC = [0] * 46
    a_dir_off = [0] * 46
    a_dir_size = [0] * 46

    off = 0
    for di, (A, d2) in enumerate(d2_meta):
        a_dir_A[di] = A
        a_dir_nC[di] = 2 ** A
        a_dir_off[di] = off
        a_dir_size[di] = 2 ** (8 - A)
        off += 2 ** A
    require(off == 511, "2-adic offset mismatch")
    for di, (A, d2) in enumerate(d2_meta):
        if A < 4:
            if A == 0:
                ch = d2_lookup[(1, (1, 0))]
            else:
                ch = d2_lookup[(A + 1, d2)]
            a_parent_child_dir[di] = ch
            a_c2_step[di] = 2 ** A
            # Verify exact disjoint union for EVERY coset!
            ch_off = a_dir_off[ch]
            for c2 in range(2 ** A):
                p_set = set(l2_coset_pts[a_dir_off[di] + c2])
                c_a = set(l2_coset_pts[ch_off + c2])
                c_b = set(l2_coset_pts[ch_off + c2 + 2 ** A])
                require(c_a.isdisjoint(c_b) and (c_a | c_b) == p_set, f"2-adic rollup mismatch at {di},{c2}")

    # Build a4_pts[24][16][16]
    a4_pts_arr = (ctypes.c_uint8 * (24 * 16 * 16))()
    for d4 in range(24):
        base = 127 + d4 * 16
        for c4 in range(16):
            pts = l2_coset_pts[base + c4]
            require(len(pts) == 16, "a4 coset size != 16")
            for t, v in enumerate(pts):
                a4_pts_arr[(d4 * 16 + c4) * 16 + t] = v

    # Build 3-adic hierarchical mappings
    d3_lookup = {d3_meta[j]: j for j in range(len(d3_meta))}
    b_dir_B = [0] * 17
    b_dir_nC = [0] * 17
    b_dir_off = [0] * 17
    b_dir_size = [0] * 17
    off3 = 0
    for dj, (B, d3) in enumerate(d3_meta):
        b_dir_B[dj] = B
        b_dir_nC[dj] = 3 ** B
        b_dir_off[dj] = off3
        b_dir_size[dj] = 3 ** (4 - B)
        off3 += 3 ** B
    require(off3 == 121, "3-adic offset mismatch")

    b2_lo_arr = (ctypes.c_uint64 * (12 * 9))()
    b2_hi_arr = (ctypes.c_uint64 * (12 * 9))()
    for d in range(12):
        base = 13 + d * 9
        for c in range(9):
            ml, mh = 0, 0
            for i3 in l3_coset_pts[base + c]:
                if i3 < 64:
                    ml |= 1 << i3
                else:
                    mh |= 1 << (i3 - 64)
            b2_lo_arr[d * 9 + c] = ml
            b2_hi_arr[d * 9 + c] = mh

    b1_src_dir = (ctypes.c_int * 4)()
    b1_src_c = (ctypes.c_int * (4 * 3 * 3))()
    for d1 in range(4):
        _, d3 = d3_meta[1 + d1]
        ds_global = d3_lookup[(2, d3)]
        ds = ds_global - 5
        b1_src_dir[d1] = ds
        for c1 in range(3):
            p_set = set(l3_coset_pts[1 + d1 * 3 + c1])
            u_set = set()
            for m in range(3):
                c2 = c1 + 3 * m
                b1_src_c[(d1 * 3 + c1) * 3 + m] = c2
                u_set |= set(l3_coset_pts[13 + ds * 9 + c2])
            require(u_set == p_set, f"3-adic rollup mismatch at {d1},{c1}")

    # Pack orbit masks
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

    # W15A-02 exact alpha_exact(A, B) upper bounds
    decoupled_alpha = {
        (0, 0): F(2257, 5184), (0, 1): F(533, 864), (0, 2): F(179, 288),
        (1, 0): F(211, 288),   (1, 1): F(41, 48),   (1, 2): F(41, 48),
        (2, 0): F(107, 144),   (2, 1): F(7, 8),     (2, 2): F(7, 8),
        (3, 0): F(107, 144),   (3, 1): F(7, 8),     (3, 2): F(7, 8),
        (4, 0): F(107, 144),   (4, 1): F(7, 8),     (4, 2): F(7, 8),
    }
    alpha_num_arr = (ctypes.c_int64 * 15)(*[decoupled_alpha[(A, B)].numerator for A in range(5) for B in range(3)])
    alpha_den_arr = (ctypes.c_int64 * 15)(*[decoupled_alpha[(A, B)].denominator for A in range(5) for B in range(3)])

    so_path = compile_kernel()
    lib = ctypes.CDLL(so_path)
    out_num = (ctypes.c_int64 * 15)()
    out_den = (ctypes.c_int64 * 15)()
    out_info = (ctypes.c_int * (15 * 3))()
    out_c = (ctypes.c_int * (15 * 2))()
    out_rep = (ctypes.c_int * (15 * 8))()
    out_stats = (ctypes.c_uint64 * 4)()

    print(f"Setup complete in {time.time() - t0:.2f}s. Running 2-pass exact C sweep...")
    t1 = time.time()
    lib.solve_all_cosets(
        reps_arr, all_lo, all_hi,
        b2_lo_arr, b2_hi_arr, b1_src_dir, b1_src_c, a4_pts_arr,
        (ctypes.c_int * 46)(*a_parent_child_dir),
        (ctypes.c_int * 46)(*a_c2_step),
        (ctypes.c_int * 46)(*a_dir_A),
        (ctypes.c_int * 46)(*a_dir_nC),
        (ctypes.c_int * 46)(*a_dir_off),
        (ctypes.c_int * 46)(*a_dir_size),
        (ctypes.c_int * 17)(*b_dir_B),
        (ctypes.c_int * 17)(*b_dir_nC),
        (ctypes.c_int * 17)(*b_dir_off),
        (ctypes.c_int * 17)(*b_dir_size),
        alpha_num_arr, alpha_den_arr,
        9060,  # pass 1 warm start (worst ~500 orbits)
        out_num, out_den, out_info, out_c, out_rep, out_stats,
    )
    dt = time.time() - t1
    seen, p1_eval, p2_eval, min_surv = [int(x) for x in out_stats]
    print(f"2-pass exact sweep finished in {dt:.2f}s:")
    print(f"  orbits_seen={seen}, pass1_eval={p1_eval}, pass2_eval={p2_eval}, min_surv={min_surv}")
    require(seen == 248832 and min_surv == 9028, "sweep sanity mismatch")

    D0 = F(5184, 2257)
    rho_exact = {}
    bucket_records = {}
    print("\n=== EXACT COUPLED rho_exact(A, B) over ALL 248,832 Orbits x ALL Affine Cosets ===")
    print(f"{'(A,B)':>6} | {'rho_exact':>16} {'dec':>10} | {'W15A alpha*D0':>13} {'drop%':>7} | {'hit/|L|':>12} {'|S(t)|':>6} | {'witness'}")
    print("-" * 128)
    for A in range(5):
        for B in range(3):
            idx = A * 3 + B
            dec_val = decoupled_alpha[(A, B)] * D0
            if (A, B) == (0, 0):
                rho_exact[(0, 0)] = F(1)
                print(f"{'(0,0)':>6} | {'1':>16} {1.0:>10.6f} | {1.0:>13.6f} {0.0:>6.2f}% | {'identically':>12} {'all':>6} | trivial whole space")
                bucket_records["(0,0)"] = {
                    "A": 0, "B": 0, "rho_exact": "1", "rho_float": "1.0000000000",
                    "decoupled_alpha_D0": "1", "drop_pct": "0.0000",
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
            require(Ad == A and Bd == B, "bucket metadata mismatch")

            # Pure-Python independent verification!
            hit_py, s_py, Lsz = verify_witness_pure_python(G_crt, targets, A, d2, c2, B, d3, c3)
            require(hit_py == hit_c and s_py == out_den[idx], f"verify mismatch at {(A,B)}: {(hit_py,s_py)} vs {(hit_c,out_den[idx])}")
            rho_val = F(20736, Lsz) * F(hit_py, s_py)
            require(rho_val == F(out_num[idx], out_den[idx]), "rho fraction mismatch")
            require(rho_val <= dec_val, f"coupled exceeds decoupled at {(A,B)}: {rho_val} > {dec_val}")
            rho_exact[(A, B)] = rho_val
            drop_pct = (1 - rho_val / dec_val) * 100
            alpha_at_w = F(hit_py, Lsz)
            print(f"{str((A,B)):>6} | {str(rho_val):>16} {float(rho_val):>10.6f} | {float(dec_val):>13.6f} {float(drop_pct):>6.2f}% | {str(alpha_at_w):>12} {s_py:>6} | {targets} d2={d2} c2={c2} d3={d3} c3={c3}")
            bucket_records[f"({A},{B})"] = {
                "A": A, "B": B,
                "rho_exact": str(rho_val),
                "rho_float": f"{float(rho_val):.10f}",
                "decoupled_alpha_D0": str(dec_val),
                "drop_pct": f"{float(drop_pct):.4f}",
                "hit": hit_py, "L_size": Lsz, "S_t": s_py,
                "alpha_at_witness": str(alpha_at_w),
                "targets": list(targets),
                "d2": list(d2), "c2": c2,
                "d3": list(d3), "c3": c3,
            }

    c_coupled = compute_C_eff_coupled(rho_exact)
    c_w15a = F(65500, 2257)
    c_codex = F(73423, 2257)
    c_raw = F(63, 4) * D0
    require(c_coupled <= c_w15a, f"C_eff coupled > W15A: {c_coupled} > {c_w15a}")

    print("\n=== C_eff(B0b) COMPARISON (EXACT RATIONALS) ===")
    print(f"Codex raw (63/4)*D0         = {c_raw} = {float(c_raw):.10f}")
    print(f"Codex anchor-aware          = {c_codex} = {float(c_codex):.10f}")
    print(f"W15A-02 decoupled exact     = {c_w15a} = {float(c_w15a):.10f}  ({float((1 - c_w15a/c_codex)*100):.2f}% vs Codex)")
    print(f"W15B-04 COUPLED EXACT       = {c_coupled} = {float(c_coupled):.10f}  ({float((1 - c_coupled/c_w15a)*100):.4f}% vs W15A-02, {float((1 - c_coupled/c_codex)*100):.2f}% vs Codex, {float((1 - c_coupled/c_raw)*100):.2f}% vs raw)")

    # Save exact JSON results for w15b04_suffix_recert.py
    result = {
        "C_eff_coupled": str(c_coupled),
        "C_eff_coupled_num": str(c_coupled.numerator),
        "C_eff_coupled_den": str(c_coupled.denominator),
        "C_eff_coupled_float": f"{float(c_coupled):.12f}",
        "C_eff_w15a": str(c_w15a),
        "C_eff_codex": str(c_codex),
        "D0": str(D0),
        "orbits_swept": seen,
        "pass1_eval": p1_eval,
        "pass2_eval": p2_eval,
        "min_survivors": min_surv,
        "buckets": bucket_records,
    }
    json_path = os.path.join(OUT_DIR, "w15b04_coupled_results.json")
    with open(json_path, "w") as f:
        json.dump(result, f, indent=2)
    print(f"\nSaved exact results to {json_path}")
    print(f"Total runtime: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
