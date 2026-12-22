#!/usr/bin/env python3
"""W15B-04: Exact coupled all-248,832-orbit Pierpont {2,3}-smooth residual under B0b.

Computes, over ALL 248,832 canonical translation orbits t of B0b and ALL affine cosets
c = (c2, c3) of each of the top 15 {2,3}-smooth Pierpont primes p (i_p <= 2, e <= 10^12,
p not in B0b):
  1. Per-prime exact coupled rho_p = max_t max_c (|S(t) ∩ L_p(c)|/|L_p|) / (|S(t)|/20736)
  2. Simultaneous orbit-coupled sum: max_t sum_{p in top 15} max_c rho_t(L_p(c)) / e_p
  3. Conservative tail bound D0 * (sum_{remaining 21 primes <= 1e12} 1/e + exact_tail(>1e12))

Zero bare asserts, zero float64 in proved/exact comparisons. Every winning witness is
independently verified in pure Python directly against base_verify.grid(p).
"""
import ctypes
import json
import os
import subprocess
import sys
import time
from fractions import Fraction as F
from math import gcd

CODEX_DIR = "/working_dir/c_05ebc1c45a6b7b9d/artifacts/codex_wave14_research"
W15A_DIR = "/working_dir/c_ae1a4b206f86aab7"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

sys.path.insert(0, CODEX_DIR)
sys.path.insert(0, W15A_DIR)

from base_verify import P, M, require
from trackC_smooth23 import is_prime_det, is_exact_order_23, exact_tail_sum, B0B, D0_B0B
from w15b04_coupled_b0b import build_orbits_crt, verify_witness_pure_python

# Exact top-15 Pierpont prime directions (d2 mod 16, d3 mod 9) verified in W15A-02 trackC_exact_dirs_and_trackB.py
TOP15_DIRS = [
    (193,   96,   2, 5, 1, (1, 10), (1, 0), F(2, 3)),
    (109,   108,  1, 2, 3, (1, 0),  (3, 7), F(2, 3)),
    (163,   162,  1, 1, 4, (1, 1),  (1, 2), F(41, 48)),
    (433,   216,  2, 3, 3, (7, 0),  (6, 4), F(2, 3)),
    (257,   256,  1, 8, 0, (0, 1),  (0, 0), F(13, 18)),
    (769,   384,  2, 7, 1, (11, 8), (2, 2), F(2, 3)),
    (487,   486,  1, 1, 5, (0, 1),  (4, 1), F(53, 72)),
    (1153,  576,  2, 6, 2, (14, 7), (7, 7), F(3, 4)),
    (1297,  648,  2, 3, 4, (7, 4),  (1, 8), F(13, 18)),
    (1459,  1458, 1, 1, 6, (1, 1),  (3, 1), F(19, 24)),
    (3457,  1728, 2, 6, 3, (5, 15), (6, 4), F(19, 24)),
    (2917,  2916, 1, 2, 6, (1, 2),  (6, 4), F(2, 3)),
    (10369, 5184, 2, 6, 4, (4, 1),  (1, 5), F(13, 18)),
    (12289, 6144, 2, 11, 1, (3, 12), (1, 0), F(2, 3)),
    (39367, 39366, 1, 1, 9, (0, 1), (0, 1), F(25, 36)),
]

C_SOURCE = r"""
#include <stdint.h>
#include <stdlib.h>

#define NP 8
#define N2 256
#define NTOT 20736
#define FULL_HI ((1ULL << 17) - 1ULL)
#define NQ 15

static int n_reps[NP];
static uint64_t *m_lo[NP];
static uint64_t *m_hi[NP];

static int q_n2[NQ], q_n3[NQ];
static int64_t q_scale[NQ];   // 2^A * 3^B
static int64_t q_e[NQ];       // e_p
static int q_c2_off[NQ][17];
static uint8_t q_c2_pts[NQ][256]; // partition of 0..255 into n2 cosets
static uint64_t q_c3_lo[NQ][9];
static uint64_t q_c3_hi[NQ][9];

static int64_t best_num[NQ];
static int64_t best_den[NQ];
static int best_hit[NQ];
static int best_c2[NQ];
static int best_c3[NQ];
static int best_rep[NQ][NP];

// Simultaneous sum: sum_{q=0}^{NQ-1} (max_c h_q * scale_q / e_q) / s_cnt
// Multiply through by LCM of e_q? Even easier: scale each term by E_LCM / e_q
// Wait: max(e_q) = 39366, LCM(e_q) is 2^11 * 3^9 = 40310784! Fits in int64_t easily!
#define E_LCM 40310784LL
static int64_t q_wt[NQ]; // scale_q * (E_LCM / e_q) = (2^A * 3^B / e_q) * E_LCM = E_LCM / (2^(a-4)_+ * 3^(b-2)_+)
static __int128 sim_best_num = -1;
static int64_t sim_best_den = 1;
static int sim_best_rep[NP];
static int sim_best_hits[NQ];

static uint64_t orbits_seen = 0;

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

        __int128 sim_num = 0;
        int cur_hits[NQ];
        for (int q = 0; q < NQ; q++) {
            int n2 = q_n2[q], n3 = q_n3[q];
            int max_h = -1, mc2 = -1, mc3 = -1;
            for (int c3 = 0; c3 < n3; c3++) {
                uint64_t ml = q_c3_lo[q][c3];
                uint64_t mh = q_c3_hi[q][c3];
                uint16_t row[N2];
                for (int i2 = 0; i2 < N2; i2++) {
                    row[i2] = (uint16_t)(__builtin_popcountll(s_lo[i2] & ml) +
                                         __builtin_popcountll(s_hi[i2] & mh));
                }
                for (int c2 = 0; c2 < n2; c2++) {
                    int st = q_c2_off[q][c2];
                    int en = q_c2_off[q][c2 + 1];
                    int h = 0;
                    for (int p = st; p < en; p++) h += row[q_c2_pts[q][p]];
                    if (h > max_h) { max_h = h; mc2 = c2; mc3 = c3; }
                }
            }
            cur_hits[q] = max_h;
            sim_num += (__int128)max_h * (__int128)q_wt[q];
            int64_t num = (int64_t)max_h * q_scale[q];
            if (num * best_den[q] > best_num[q] * (int64_t)s_cnt) {
                best_num[q] = num;
                best_den[q] = s_cnt;
                best_hit[q] = max_h;
                best_c2[q] = mc2;
                best_c3[q] = mc3;
                for (int m = 0; m < NP; m++) best_rep[q][m] = cur_rep[m];
            }
        }
        if (sim_num * (__int128)sim_best_den > sim_best_num * (__int128)s_cnt) {
            sim_best_num = sim_num;
            sim_best_den = s_cnt;
            for (int m = 0; m < NP; m++) sim_best_rep[m] = cur_rep[m];
            for (int q = 0; q < NQ; q++) sim_best_hits[q] = cur_hits[q];
        }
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

int solve_pierpont(
    const int *reps_in,
    const uint64_t *all_lo,
    const uint64_t *all_hi,
    const int *qn2_in,
    const int *qn3_in,
    const int64_t *qscale_in,
    const int64_t *qe_in,
    const int *qc2_off_in,
    const uint8_t *qc2_pts_in,
    const uint64_t *qc3_lo_in,
    const uint64_t *qc3_hi_in,
    int64_t *out_num,
    int64_t *out_den,
    int *out_hit,
    int *out_c2,
    int *out_c3,
    int *out_rep,
    int64_t *out_sim_num_lo,
    int64_t *out_sim_num_hi,
    int64_t *out_sim_den,
    int *out_sim_rep,
    uint64_t *out_seen
) {
    size_t offset = 0;
    for (int k = 0; k < NP; k++) {
        n_reps[k] = reps_in[k];
        m_lo[k] = (uint64_t *)(all_lo + offset);
        m_hi[k] = (uint64_t *)(all_hi + offset);
        offset += (size_t)n_reps[k] * N2;
    }
    for (int q = 0; q < NQ; q++) {
        q_n2[q] = qn2_in[q];
        q_n3[q] = qn3_in[q];
        q_scale[q] = qscale_in[q];
        q_e[q] = qe_in[q];
        q_wt[q] = (E_LCM / qe_in[q]) * qscale_in[q];
        for (int i = 0; i <= 16; i++) q_c2_off[q][i] = qc2_off_in[q * 17 + i];
        for (int i = 0; i < 256; i++) q_c2_pts[q][i] = qc2_pts_in[q * 256 + i];
        for (int i = 0; i < 9; i++) {
            q_c3_lo[q][i] = qc3_lo_in[q * 9 + i];
            q_c3_hi[q][i] = qc3_hi_in[q * 9 + i];
        }
        best_num[q] = -1;
        best_den[q] = 1;
    }
    sim_best_num = -1;
    sim_best_den = 1;
    orbits_seen = 0;

    uint64_t u0_lo[N2] = {0}, u0_hi[N2] = {0};
    int cur_rep[NP] = {0};
    rec(0, u0_lo, u0_hi, cur_rep);

    for (int q = 0; q < NQ; q++) {
        out_num[q] = best_num[q];
        out_den[q] = best_den[q];
        out_hit[q] = best_hit[q];
        out_c2[q] = best_c2[q];
        out_c3[q] = best_c3[q];
        for (int m = 0; m < NP; m++) out_rep[q * NP + m] = best_rep[q][m];
    }
    *out_sim_num_lo = (int64_t)(sim_best_num & 0xFFFFFFFFFFFFFFFFULL);
    *out_sim_num_hi = (int64_t)(sim_best_num >> 64);
    *out_sim_den = sim_best_den;
    for (int m = 0; m < NP; m++) out_sim_rep[m] = sim_best_rep[m];
    *out_seen = orbits_seen;
    return 0;
}
"""


def main():
    t0 = time.time()
    R, masks_crt, G_crt = build_orbits_crt()

    c_path = os.path.join(OUT_DIR, "pierpont_coupled_kernel.c")
    so_path = os.path.join(OUT_DIR, "pierpont_coupled_kernel.so")
    with open(c_path, "w") as f:
        f.write(C_SOURCE)
    subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", c_path, "-o", so_path], check=True)
    lib = ctypes.CDLL(so_path)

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

    NQ = len(TOP15_DIRS)
    qn2 = (ctypes.c_int * NQ)()
    qn3 = (ctypes.c_int * NQ)()
    qscale = (ctypes.c_int64 * NQ)()
    qe = (ctypes.c_int64 * NQ)()
    qc2_off = (ctypes.c_int * (NQ * 17))()
    qc2_pts = (ctypes.c_uint8 * (NQ * 256))()
    qc3_lo = (ctypes.c_uint64 * (NQ * 9))()
    qc3_hi = (ctypes.c_uint64 * (NQ * 9))()

    E_LCM = 2 ** 11 * 3 ** 9
    for q, (p, e, ip, a, b, d2, d3, alpha_w15a) in enumerate(TOP15_DIRS):
        require(E_LCM % e == 0, f"E_LCM not divisible by {e}")
        A = min(a, 4)
        B = min(b, 2)
        mod2 = 2 ** A
        mod3 = 3 ** B
        qn2[q] = mod2
        qn3[q] = mod3
        qscale[q] = mod2 * mod3
        qe[q] = e
        off = 0
        for c2 in range(mod2):
            qc2_off[q * 17 + c2] = off
            pts = [k2 * 16 + l2 for k2 in range(16) for l2 in range(16)
                   if mod2 == 1 or (d2[0] * k2 + d2[1] * l2) % mod2 == c2]
            for v in pts:
                qc2_pts[q * 256 + off] = v
                off += 1
        qc2_off[q * 17 + mod2] = off
        require(off == 256, "2-adic partition mismatch")
        for c3 in range(mod3):
            ml, mh = 0, 0
            for k3 in range(9):
                for l3 in range(9):
                    if mod3 == 1 or (d3[0] * k3 + d3[1] * l3) % mod3 == c3:
                        i3 = k3 * 9 + l3
                        if i3 < 64:
                            ml |= 1 << i3
                        else:
                            mh |= 1 << (i3 - 64)
            qc3_lo[q * 9 + c3] = ml
            qc3_hi[q * 9 + c3] = mh

    out_num = (ctypes.c_int64 * NQ)()
    out_den = (ctypes.c_int64 * NQ)()
    out_hit = (ctypes.c_int * NQ)()
    out_c2 = (ctypes.c_int * NQ)()
    out_c3 = (ctypes.c_int * NQ)()
    out_rep = (ctypes.c_int * (NQ * 8))()
    out_sim_lo = ctypes.c_int64(0)
    out_sim_hi = ctypes.c_int64(0)
    out_sim_den = ctypes.c_int64(0)
    out_sim_rep = (ctypes.c_int * 8)()
    out_seen = ctypes.c_uint64(0)

    t1 = time.time()
    lib.solve_pierpont(
        reps_arr, all_lo, all_hi, qn2, qn3, qscale, qe, qc2_off, qc2_pts, qc3_lo, qc3_hi,
        out_num, out_den, out_hit, out_c2, out_c3, out_rep,
        ctypes.byref(out_sim_lo), ctypes.byref(out_sim_hi), ctypes.byref(out_sim_den),
        out_sim_rep, ctypes.byref(out_seen),
    )
    require(out_seen.value == 248832, f"incomplete sweep: {out_seen.value}")
    print(f"Exact Pierpont all-248,832-orbit sweep finished in {time.time() - t1:.2f}s")

    print(f"\n{'p':>7} {'e':>7} {'(A,B)':>6} | {'rho_p(coup)':>14} {'W15A D0*al':>11} {'drop%':>7} | {'rho_p/e':>10} {'W15A/e':>10} | {'witness |S(t)|'}")
    print("-" * 108)
    sum_coup = F(0)
    sum_w15a = F(0)
    for q, (p, e, ip, a, b, d2, d3, alpha_w15a) in enumerate(TOP15_DIRS):
        A, B = min(a, 4), min(b, 2)
        rep = tuple(out_rep[q * 8 + k] for k in range(8))
        targets = tuple(R[k][rep[k]] for k in range(8))
        hit_py, s_py, Lsz = verify_witness_pure_python(G_crt, targets, A, d2, out_c2[q], B, d3, out_c3[q])
        require(hit_py == out_hit[q] and s_py == out_den[q], f"verify mismatch p={p}")
        rho_p = F(20736, Lsz) * F(hit_py, s_py)
        require(rho_p == F(out_num[q], out_den[q]), "rho mismatch")
        w15a_rho = D0_B0B * alpha_w15a
        require(rho_p <= w15a_rho, f"coupled > decoupled for p={p}")
        drop_pct = (1 - rho_p / w15a_rho) * 100
        sum_coup += rho_p * F(1, e)
        sum_w15a += w15a_rho * F(1, e)
        print(f"{p:>7} {e:>7} {str((A,B)):>6} | {float(rho_p):>14.6f} {float(w15a_rho):>11.6f} {float(drop_pct):>6.2f}% | {float(rho_p/e):>10.7f} {float(w15a_rho/e):>10.7f} | {s_py:>6}")

    # Simultaneous sum over ALL 248,832 orbits
    sim_lo_u = out_sim_lo.value & 0xFFFFFFFFFFFFFFFF
    sim_hi_u = out_sim_hi.value & 0xFFFFFFFFFFFFFFFF
    sim_num_int = (sim_hi_u << 64) | sim_lo_u
    sim_sum = F(sim_num_int, E_LCM * out_sim_den.value)
    sim_targets = tuple(R[k][out_sim_rep[k]] for k in range(8))

    # Remaining 21 primes <= 1e12 + exact tail > 1e12 (unconditioned D0 * sum(1/e))
    X = 10 ** 12
    primes = []
    a = 0
    while (1 << a) <= X:
        b = 0
        while (1 << a) * (3 ** b) <= X:
            e = (1 << a) * (3 ** b)
            for ip in (1, 2):
                p = ip * e + 1
                if p > 3 and p not in B0B and is_prime_det(p) and is_exact_order_23(p, e, a, b, ip):
                    primes.append((p, e, ip, a, b))
            b += 1
        a += 1
    primes.sort(key=lambda x: (x[1], x[0]))
    rest_tail = D0_B0B * (sum(F(1, e) for _, e, _, _, _ in primes[15:]) + exact_tail_sum(X))

    def ceil_1e12(fr):
        return (fr.numerator * 10 ** 12 + fr.denominator - 1) // fr.denominator

    tot_sum_coup = sum_coup + rest_tail
    tot_sim_coup = sim_sum + rest_tail
    w15a_tot = F(72322955809, 10 ** 12)

    print("\n=== {2,3}-SMOOTH PIERPONT RESIDUAL SUMMARY ===")
    print(f"Top-15 W15A-02 decoupled sum           = {float(sum_w15a):.10f}")
    print(f"Top-15 W15B-04 per-prime coupled sum   = {float(sum_coup):.10f}  ({float((1 - sum_coup/sum_w15a)*100):.2f}% drop)")
    print(f"Top-15 W15B-04 SIMULTANEOUS max_t sum  = {float(sim_sum):.10f}  ({float((1 - sim_sum/sum_w15a)*100):.2f}% drop, witness={sim_targets})")
    print(f"Rest (21 primes + tail > 1e12) D0/e UB = {float(rest_tail):.10f}")
    print(f"TOTAL per-prime coupled ceil@1e12      = {ceil_1e12(tot_sum_coup)} / 10^12 ({float(tot_sum_coup):.10f})")
    print(f"TOTAL SIMULTANEOUS coup ceil@1e12      = {ceil_1e12(tot_sim_coup)} / 10^12 ({float(tot_sim_coup):.10f})")
    print(f"vs W15A-02 total D0*S_dir              = {float(w15a_tot):.10f} (sim drop: {float((1 - tot_sim_coup/w15a_tot)*100):.2f}%)")

    out_json = {
        "top15_w15a_decoupled_float": f"{float(sum_w15a):.12f}",
        "top15_per_prime_coupled_float": f"{float(sum_coup):.12f}",
        "top15_simultaneous_coupled_float": f"{float(sim_sum):.12f}",
        "sim_witness_targets": list(sim_targets),
        "rest_tail_ub_float": f"{float(rest_tail):.12f}",
        "total_per_prime_coupled_ceil_1e12": ceil_1e12(tot_sum_coup),
        "total_simultaneous_coupled_ceil_1e12": ceil_1e12(tot_sim_coup),
    }
    with open(os.path.join(OUT_DIR, "w15b04_pierpont_results.json"), "w") as f:
        json.dump(out_json, f, indent=2)
    print(f"Total runtime: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
