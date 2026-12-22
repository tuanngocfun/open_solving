#!/usr/bin/env python3
"""Wave 19A-04: Mid-Band (2000, 15187) Pure-Integer Ball DFT Closure + D2 Gap Seal.

Certifies ALL 1,469 primes q in (2000, 15187) under wheel M = 385 = 5*7*11:
  - (2000, 10000]: 926 primes (closes Wave 17 c128 gap outside q=2003)
  - (10000, 15187): 543 primes (replaces un-audited w16a c128 subtotal up to q_0=15,187)

Zero numpy, zero complex128, zero float arithmetic in any certified bound, zero bare asserts.
Uses pure-integer arbitrary-precision complex ball arithmetic at scale B = 10^40
and exact directed rounding at scale S = 10^24.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt
from multiprocessing import Pool
from time import perf_counter
import argparse
import hashlib
import json
import os
import pickle
import sys

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W17A02_JSON = os.path.join(W17_DIR, "w17a02_midband_results.json")
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W17_DIR)
sys.path.insert(0, W15B03_DIR)

import w17a01_heavy16_m385 as h16b
import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

# ---------- Exact Constants ----------
M = 385
PRIMES_M = [5, 7, 11]
Q_LOW = 2000
Q_MID = 10000
Q_HIGH = 15187  # exclusive: exact floating-free cutoff q_0 = 15,187 from Wave 18A-07
E_CUT = 5_000_000
DMAX = 500

S = h16b.S          # 10^24
B = h16b.B          # 10^40
BM1 = B - 1
D_PRIOR = h16b.D_PRIOR      # 20/17
DELTA = h16b.DELTA          # 3/20
CHARGE_DEN = h16b.CHARGE_DEN  # 51/100
D0 = h16b.D0                # 5184/2257
CAP_78 = h16b.CAP_78        # 4536/2257
MAX_RHO = h16b.MAX_RHO      # 756/383
RHO_EXACT = h16b.RHO_EXACT
BUCKETS = h16b.BUCKETS
BALL_ONE = h16b.BALL_ONE
BALL_ZERO = h16b.BALL_ZERO

cdiv = h16b.cdiv
fdiv = h16b.fdiv
b_mul = h16b.b_mul
b_add = h16b.b_add


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def frac_floor_S(fr):
    return fdiv(fr.numerator * S, fr.denominator)


def frac_ceil_S(fr):
    return cdiv(fr.numerator * S, fr.denominator)


def fmt_S(val_S):
    """Exact decimal formatting of integer scaled by S = 10^24 (zero floats)."""
    if val_S < 0:
        return "-" + fmt_S(-val_S)
    return f"{val_S // S}.{val_S % S:024d}"


def fmt_ms(dt_s):
    """Format duration in seconds using integer milliseconds (zero float JSON fields)."""
    ms = int(dt_s * 1000)
    return f"{ms // 1000}.{ms % 1000:03d}"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_is_prime_bytearray(limit):
    b = bytearray(b"\x01") * (limit + 1)
    if limit >= 0:
        b[0] = 0
    if limit >= 1:
        b[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if b[p]:
            b[p * p::p] = bytes((limit - p * p) // p + 1)
    return b


def build_conj_map(primes_m):
    """Exact conjugation involution c -> conj(c) on the M = prod(primes_m) character basis."""
    conj_per_prime = []
    for ell in primes_m:
        phi = ell - 1
        cmap = [0] * ell
        for k in range(phi):
            ck = (-k) % phi
            cmap[k + 1] = ck + 1
        conj_per_prime.append(cmap)
    # Product order in build_mod_basis_ball is lexicographic: outer=ell_0, ..., inner=ell_{-1}
    total = 1
    for ell in primes_m:
        total *= ell
    conj_idx = [0] * total
    for c in range(total):
        x = c
        digs = [0] * len(primes_m)
        for pos in range(len(primes_m) - 1, -1, -1):
            ell = primes_m[pos]
            digs[pos] = x % ell
            x //= ell
        cdigs = [conj_per_prime[pos][digs[pos]] for pos in range(len(primes_m))]
        cc = 0
        for pos, ell in enumerate(primes_m):
            cc = cc * ell + cdigs[pos]
        conj_idx[c] = cc
    return conj_idx


def build_orbits(m_val, conj_idx):
    """Partition [0..m_val-1]^2 under {id, swap, conj, swap*conj}."""
    seen = set()
    orbits = []
    total_w = 0
    for i in range(m_val):
        ci = conj_idx[i]
        for j in range(i, m_val):
            cj = conj_idx[j]
            grp = {(i, j), (j, i), (ci, cj), (cj, ci)}
            rep = min(grp)
            if rep not in seen:
                seen.add(rep)
                w = len(grp)
                orbits.append((rep[0], rep[1], w))
                total_w += w
    check(total_w == m_val * m_val, f"Orbit weight sum {total_w} != {m_val * m_val}")
    return orbits


def ball_interval_S(re_B, rad_B):
    """Exact certified integer [lo_S, hi_S] for real ball [re_B - rad_B, re_B + rad_B] at scale B -> S."""
    lo_S = fdiv((re_B - rad_B) * S, B)
    hi_S = cdiv((re_B + rad_B) * S, B)
    return lo_S, hi_S


# Precomputed rational lower/upper bounds for (20/17)^k and rho_exact
RHO_EXACT_LO_S = {k: frac_floor_S(v) for k, v in RHO_EXACT.items()}
ODD_W_LO_S = [frac_floor_S(D_PRIOR ** k) for k in range(16)]


def get_odd_w_lo_S(k):
    if k < len(ODD_W_LO_S):
        return ODD_W_LO_S[k]
    return frac_floor_S(D_PRIOR ** k)


# ---------- Stage A: Fork-shared pure-integer complex ball 2D DFT sweep ----------
_G_BF_FLAT = None
_G_BR_FLAT = None
_G_PRIOR_ITEMS = None   # list of (idx_r, tab_r_4) for r < target_qs[0]
_G_TARG_ITEMS = None    # list of (q_idx_r, q_tab_r_4, f_idx_r, f_tab_r_4) for q in target_qs
_G_N_TARG = 0


def _pack_table_4(tab):
    """Convert n x n table of (r, i, e) into n x n table of (r, i, e, |r|+|i|)."""
    n = len(tab)
    out = [[None] * n for _ in range(n)]
    for a in range(n):
        row = tab[a]
        orow = out[a]
        for b in range(n):
            re, im, er = row[b]
            m = (re if re >= 0 else -re) + (im if im >= 0 else -im)
            orow[b] = (re, im, er, m)
    return out


def build_local_2d_q_table_fast(psi, q):
    """Build exact ball lookup table for local_F_2d_q(q, x, y) using only <=60 inversions."""
    m_val = len(psi)
    qmod = q % m_val
    u_list = sorted({psi[c][qmod] for c in range(m_val)})
    idx = [u_list.index(psi[c][qmod]) for c in range(m_val)]
    n = len(u_list)
    f1 = [h16b.local_f_1d_q_ball(q, x) for x in u_list]
    tab = [[None] * n for _ in range(n)]
    for i in range(n):
        fi = f1[i]
        row = tab[i]
        for j in range(i, n):
            val = b_mul(fi, f1[j])
            row[j] = val
            tab[j][i] = val
    return idx, tab


def _eval_orbit_chunk(args):
    """Inlined pure-integer complex ball 2D DFT sweep over a chunk of (i, j, w) orbits."""
    wid, orbits = args
    B_val = B
    Bm1_val = BM1
    bf_flat = _G_BF_FLAT
    br_flat = _G_BR_FLAT
    prior_items = _G_PRIOR_ITEMS
    targ_items = _G_TARG_ITEMS
    n_targ = _G_N_TARG

    f_re = [0] * n_targ
    f_rad = [0] * n_targ
    r_re = [0] * n_targ
    r_rad = [0] * n_targ
    max_mat_rad = [0] * n_targ
    t0 = perf_counter()
    n_orb = len(orbits)

    for oi, (i, j, w) in enumerate(orbits):
        bfr, bfi, bfe, bfm = bf_flat[i][j]
        brr, bri, bre, brm = br_flat[i][j]
        pr = B_val
        pi = 0
        pe = 0

        # 1. Advance product over all odd primes 5 <= r <= 2000 coprime to 385
        for idx_r, tab_r in prior_items:
            fr, fi, fe, fm = tab_r[idx_r[i]][idx_r[j]]
            nr = (pr * fr - pi * fi) // B_val
            ni = (pr * fi + pi * fr) // B_val
            pm = (pr if pr >= 0 else -pr) + (pi if pi >= 0 else -pi)
            pe = (pe * fm + fe * pm + pe * fe + Bm1_val) // B_val + 2
            pr = nr
            pi = ni

        # 2. Sweep all 1,469 target primes q in (2000, 15187)
        for t in range(n_targ):
            qi_idx, q_tab, fi_idx, f_tab = targ_items[t]
            qr, qi, qe, qm = q_tab[qi_idx[i]][qi_idx[j]]
            pm = (pr if pr >= 0 else -pr) + (pi if pi >= 0 else -pi)
            # mat = prod * fq2
            mr = (pr * qr - pi * qi) // B_val
            mi = (pr * qi + pi * qr) // B_val
            me = (pe * qm + qe * pm + pe * qe + Bm1_val) // B_val + 2
            if me > max_mat_rad[t]:
                max_mat_rad[t] = me
            mm = (mr if mr >= 0 else -mr) + (mi if mi >= 0 else -mi)

            # Re(B_flat * mat) and radius, weighted by orbit size w
            tfr = (bfr * mr - bfi * mi) // B_val
            tfe = (bfe * mm + me * bfm + bfe * me + Bm1_val) // B_val + 2
            # Re(B_rho * mat) and radius, weighted by orbit size w
            trr = (brr * mr - bri * mi) // B_val
            tre = (bre * mm + me * brm + bre * me + Bm1_val) // B_val + 2

            if w == 1:
                f_re[t] += tfr
                f_rad[t] += tfe
                r_re[t] += trr
                r_rad[t] += tre
            elif w == 2:
                f_re[t] += tfr * 2
                f_rad[t] += tfe * 2
                r_re[t] += trr * 2
                r_rad[t] += tre * 2
            else:
                f_re[t] += tfr * w
                f_rad[t] += tfe * w
                r_re[t] += trr * w
                r_rad[t] += tre * w

            # Advance prod by local_F_2d(q, ...) for subsequent primes
            fr, fi, fe, fm = f_tab[fi_idx[i]][fi_idx[j]]
            nr = (pr * fr - pi * fi) // B_val
            ni = (pr * fi + pi * fr) // B_val
            pe = (pe * fm + fe * pm + pe * fe + Bm1_val) // B_val + 2
            pr = nr
            pi = ni

        if (oi + 1) % 3000 == 0 or (oi + 1) == n_orb:
            print(f"    [worker {wid}] {oi + 1}/{n_orb} orbits ({fmt_ms(perf_counter() - t0)}s)", flush=True)

    return f_re, f_rad, r_re, r_rad, max_mat_rad


# ---------- Stage B: Pure-integer head deduction + incremental 1D Ball DFT + D2 Affine ----------
def compute_head_delta_and_survivors_exact(q, cutoff, dmax, is_prime):
    """Exact integer S=10^24 lower-bounded bucketed head deductions delta_bkt[d][u]."""
    delta_tot_S = defaultdict(int)
    delta_bkt_S = defaultdict(lambda: defaultdict(int))
    h_lo_S_map = {}
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    tail_d_orders = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        k_odd = sum(1 for r, _ in fac if r >= 5)
        odd_w_lo_S = get_odd_w_lo_S(k_odd)
        for i in bs:
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            n_adm += 1
            bad = False
            if not is_prime[p]:
                bad = True
            elif pow(2, e, p) != 1 or pow(3, e, p) != 1:
                bad = True
            elif any(pow(2, e // r, p) == 1 and pow(3, e // r, p) == 1 for r, _ in (fac + ((q, 1),))):
                bad = True
            if bad:
                k_bad += 1
            else:
                survivors.append((p, e, i, a, b, fac, odd_w_lo_S))
        n_bad += k_bad
        if not k_bad:
            continue
        w_lo_S = fdiv(k_bad * odd_w_lo_S, e)
        u = (a if a < 3 else 3, b if b < 2 else 2)
        has_big_d = False
        for d, hd in h16.divisor_weights(fac):
            if d <= dmax:
                if d not in h_lo_S_map:
                    h_lo_S_map[d] = frac_floor_S(hd)
                delta_tot_S[d] += w_lo_S
                delta_bkt_S[d][u] += w_lo_S
            else:
                has_big_d = True
        if has_big_d:
            tail_d_orders += 1

    return delta_tot_S, delta_bkt_S, h_lo_S_map, survivors, {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_surv": len(survivors),
        "tail_d_orders": tail_d_orders,
    }


def compute_affine_savings_exact(survivors, alpha_cache_S, h2_cache, h3_cache, gen_lo_cache, gen_hi_cache):
    """Exact integer S=10^24 lower bound on surviving-head affine-line savings on (Z/144Z)^2."""
    if not survivors:
        return 0, 0, 0, 0

    items = []
    for p, e, i, a, b, fac, odd_w_lo_S in survivors:
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        e_odd = e // ((1 << a) * (3 ** b))
        bw_lo_S = fdiv(odd_w_lo_S, e_odd)
        items.append((g2, g3, a, b, bw_lo_S, odd_dict))

    by_grad = defaultdict(list)
    for it in items:
        by_grad[(it[0], it[1])].append(it)
    grad_keys = list(by_grad.keys())

    def get_alpha_H_hi(g2, g2p, g3, g3p):
        k2 = (g2, g2p) if g2 <= g2p else (g2p, g2)
        k3 = (g3, g3p) if g3 <= g3p else (g3p, g3)
        if k2 not in h2_cache:
            h2_cache[k2] = aff.kernel_points(16, k2[0], k2[1])
        if k3 not in h3_cache:
            h3_cache[k3] = aff.kernel_points(9, k3[0], k3[1])
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        akey = (pts2, pts3)
        if akey not in alpha_cache_S:
            alpha_F = aff.compute_exact_alpha_for_H(pts2, pts3)
            rho_H_dec_F = alpha_F * D0
            alpha_cache_S[akey] = (len(pts2), len(pts3), frac_ceil_S(rho_H_dec_F))
        return alpha_cache_S[akey]

    def odd_gcd_boost_lo_S(d1, d2):
        boost_S = S
        if len(d1) > len(d2):
            d1, d2 = d2, d1
        for r, k1 in d1.items():
            k2 = d2.get(r)
            if k2 is not None:
                m = k1 if k1 < k2 else k2
                boost_S = fdiv(boost_S * (r ** m) * 17, 20)
        return boost_S

    def get_gen_23(A_val, B_val):
        key = (A_val, B_val)
        if key not in gen_lo_cache:
            ac = A_val if A_val < 4 else 4
            bc = B_val if B_val < 2 else 2
            rf = RHO_EXACT[(ac, bc)]
            den = rf.denominator * (1 << A_val) * (3 ** B_val)
            num = rf.numerator * S
            gen_lo_cache[key] = fdiv(num, den)
            gen_hi_cache[key] = cdiv(num, den)
        return gen_lo_cache[key], gen_hi_cache[key]

    tot_save_lo_S = 0
    tot_gen_hi_S = 0
    tot_aff_hi_S = 0
    n_improved = 0

    for idx1, gk1 in enumerate(grad_keys):
        g2, g3 = gk1
        lst1 = by_grad[gk1]
        for idx2 in range(idx1, len(grad_keys)):
            gk2 = grad_keys[idx2]
            g2p, g3p = gk2
            lst2 = by_grad[gk2]
            sz2, sz3, rho_H_dec_hi_S = get_alpha_H_hi(g2, g2p, g3, g3p)
            num_h = rho_H_dec_hi_S * sz2 * sz3
            if idx1 == idx2:
                n1 = len(lst1)
                for ii in range(n1):
                    _, _, a1, b1, bw1_S, od1 = lst1[ii]
                    for jj in range(ii, n1):
                        _, _, a2, b2, bw2_S, od2 = lst1[jj]
                        mult = 1 if ii == jj else 2
                        A_val = a1 if a1 > a2 else a2
                        B_val = b1 if b1 > b2 else b2
                        g_lo_S, g_hi_S = get_gen_23(A_val, B_val)
                        a_rem = A_val - 4 if A_val > 4 else 0
                        b_rem = B_val - 2 if B_val > 2 else 0
                        aff_hi_S = cdiv(num_h, 20736 * (1 << a_rem) * (3 ** b_rem))
                        w_odd_lo_S = fdiv(fdiv(bw1_S * bw2_S, S) * odd_gcd_boost_lo_S(od1, od2), S) * mult
                        tot_gen_hi_S += cdiv(g_hi_S * w_odd_lo_S, S)
                        tot_aff_hi_S += cdiv((g_hi_S if g_hi_S < aff_hi_S else aff_hi_S) * w_odd_lo_S, S)
                        if aff_hi_S < g_lo_S:
                            tot_save_lo_S += fdiv((g_lo_S - aff_hi_S) * w_odd_lo_S, S)
                            n_improved += mult
            else:
                for _, _, a1, b1, bw1_S, od1 in lst1:
                    for _, _, a2, b2, bw2_S, od2 in lst2:
                        A_val = a1 if a1 > a2 else a2
                        B_val = b1 if b1 > b2 else b2
                        g_lo_S, g_hi_S = get_gen_23(A_val, B_val)
                        a_rem = A_val - 4 if A_val > 4 else 0
                        b_rem = B_val - 2 if B_val > 2 else 0
                        aff_hi_S = cdiv(num_h, 20736 * (1 << a_rem) * (3 ** b_rem))
                        w_odd_lo_S = fdiv(fdiv(bw1_S * bw2_S, S) * odd_gcd_boost_lo_S(od1, od2), S) * 2
                        tot_gen_hi_S += cdiv(g_hi_S * w_odd_lo_S, S)
                        tot_aff_hi_S += cdiv((g_hi_S if g_hi_S < aff_hi_S else aff_hi_S) * w_odd_lo_S, S)
                        if aff_hi_S < g_lo_S:
                            tot_save_lo_S += fdiv((g_lo_S - aff_hi_S) * w_odd_lo_S, S)
                            n_improved += 2

    return tot_save_lo_S, tot_gen_hi_S, tot_aff_hi_S, n_improved


def main():
    global _G_BF_FLAT, _G_BR_FLAT, _G_PRIOR_ITEMS, _G_TARG_ITEMS, _G_N_TARG
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("prep", "a", "merge", "b", "all"), default="all")
    ap.add_argument("--shard", default="0/1", help="k/n shard specification for Stage A / merge")
    args = ap.parse_args()
    shard_k_s, shard_n_s = args.shard.split("/")
    shard_k, shard_n = int(shard_k_s), int(shard_n_s)
    check(0 <= shard_k < shard_n, f"Invalid shard {args.shard}")

    t_start = perf_counter()
    print(f"=== Wave 19A-04 (stage={args.stage}, shard={args.shard}): Mid-Band (2000, 15187) Pure-Integer Ball DFT Closure ===")
    print(f"M={M}, B=10^40, S=10^24, E_CUT={E_CUT}, DMAX={DMAX}, delta=3/20, D_r=20/17, charge_den=51/100")

    h16b.verify_constants()
    is_prime = build_is_prime_bytearray(6 * E_CUT + 10)
    all_ps_up_to_high = [p for p in range(2, Q_HIGH) if is_prime[p]]
    prior_odd_ps = [r for r in all_ps_up_to_high if 5 <= r <= Q_LOW]
    target_qs = [q for q in all_ps_up_to_high if Q_LOW < q < Q_HIGH]
    qs_2000_10000 = [q for q in target_qs if q <= Q_MID]
    qs_10000_15187 = [q for q in target_qs if q > Q_MID]
    print(f"Primes: prior(5..2000)={len(prior_odd_ps)}, "
          f"(2000,10000]={len(qs_2000_10000)}, (10000,15187)={len(qs_10000_15187)}, total={len(target_qs)}")
    check(len(qs_2000_10000) == 926, f"Expected 926 primes in (2000, 10000], got {len(qs_2000_10000)}")
    check(is_prime[Q_HIGH] == 1, "Q_HIGH=15187 must be prime")

    basis_cache_pkl = os.path.join(OUT_DIR, "basis_cache.pkl")
    stage_a_json = os.path.join(OUT_DIR, "stage_a_qw_bounds.json")

    if args.stage == "prep":
        t1 = perf_counter()
        psi, c1, c2 = h16b.build_mod_basis_ball(PRIMES_M)
        idx2, idx3, t2, t3 = h16b.precompute_23_blocks(psi)
        B_flat, B_rho = h16b.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
        conj_idx = build_conj_map(PRIMES_M)
        orbits = build_orbits(M, conj_idx)
        # Verify transpose and conjugate symmetry on B_flat / B_rho (ball interval overlap)
        for a, b in [(0, 1), (1, 17), (53, 129), (100, 200), (383, 384)]:
            ca, cb = conj_idx[a], conj_idx[b]
            bf_ab, bf_ba, bf_c = B_flat[a][b], B_flat[b][a], B_flat[ca][cb]
            br_ab, br_ba, br_c = B_rho[a][b], B_rho[b][a], B_rho[ca][cb]
            check(abs(bf_ab[0] - bf_ba[0]) <= bf_ab[2] + bf_ba[2] and abs(bf_ab[1] - bf_ba[1]) <= bf_ab[2] + bf_ba[2],
                  f"B_flat transpose mismatch at ({a},{b})")
            check(abs(br_ab[0] - br_ba[0]) <= br_ab[2] + br_ba[2] and abs(br_ab[1] - br_ba[1]) <= br_ab[2] + br_ba[2],
                  f"B_rho transpose mismatch at ({a},{b})")
            check(abs(bf_ab[0] - bf_c[0]) <= bf_ab[2] + bf_c[2] and abs(bf_ab[1] + bf_c[1]) <= bf_ab[2] + bf_c[2],
                  f"B_flat conj mismatch at ({a},{b})")
            check(abs(br_ab[0] - br_c[0]) <= br_ab[2] + br_c[2] and abs(br_ab[1] + br_c[1]) <= br_ab[2] + br_c[2],
                  f"B_rho conj mismatch at ({a},{b})")
        bf_pack = _pack_table_4(B_flat)
        br_pack = _pack_table_4(B_rho)
        with open(basis_cache_pkl, "wb") as f:
            pickle.dump((bf_pack, br_pack, conj_idx, orbits), f, protocol=pickle.HIGHEST_PROTOCOL)
        print(f"Prep complete in {fmt_ms(perf_counter() - t1)}s -> {basis_cache_pkl} ({len(orbits)} orbits)", flush=True)
        return

    if args.stage == "merge":
        n_t = len(target_qs)
        f_re = [0] * n_t
        f_rad = [0] * n_t
        r_re = [0] * n_t
        r_rad = [0] * n_t
        max_mat_rad = [0] * n_t
        tot_ms = 0
        for k in range(shard_n):
            sp = os.path.join(OUT_DIR, f"stage_a_shard_{k}_of_{shard_n}.json")
            with open(sp) as f:
                sd = json.load(f)
            check(sd["n_primes"] == n_t, f"Shard {k} n_primes mismatch")
            s_parts = sd["sweep_s"].split(".")
            tot_ms += int(s_parts[0]) * 1000 + int(s_parts[1])
            for t in range(n_t):
                f_re[t] += int(sd["f_re"][t])
                f_rad[t] += int(sd["f_rad"][t])
                r_re[t] += int(sd["r_re"][t])
                r_rad[t] += int(sd["r_rad"][t])
                mr = int(sd["max_mat_rad"][t])
                if mr > max_mat_rad[t]:
                    max_mat_rad[t] = mr
        qw_bounds = {}
        for t in range(n_t):
            q = target_qs[t]
            f_lo, f_hi = ball_interval_S(f_re[t], f_rad[t])
            r_lo, r_hi = ball_interval_S(r_re[t], r_rad[t])
            qw_bounds[q] = (f_lo, f_hi, r_lo, r_hi, f_re[t], f_rad[t], r_re[t], r_rad[t], max_mat_rad[t])
        with open(stage_a_json, "w") as f:
            json.dump({
                "stage_a_ball_2d_dft_s": f"{tot_ms // 1000}.{tot_ms % 1000:03d}",
                "M": M,
                "B": str(B),
                "S": str(S),
                "n_primes": n_t,
                "n_shards": shard_n,
                "qw_bounds": {str(q): [str(x) for x in qw_bounds[q]] for q in target_qs},
            }, f)
        print(f"Merged {shard_n} shards -> {stage_a_json} (sum_sweep_s={tot_ms // 1000}.{tot_ms % 1000:03d}s, "
              f"sha256={sha256_file(stage_a_json)})", flush=True)
        return

    # Build pure-integer complex ball basis (fast ~0.7s)
    psi, c1, c2 = h16b.build_mod_basis_ball(PRIMES_M)

    if args.stage in ("a", "all"):
        if os.path.exists(basis_cache_pkl):
            t1 = perf_counter()
            with open(basis_cache_pkl, "rb") as f:
                bf_pack, br_pack, conj_idx, orbits = pickle.load(f)
            print(f"Loaded basis_cache.pkl ({len(orbits)} orbits) in {fmt_ms(perf_counter() - t1)}s", flush=True)
        else:
            t1 = perf_counter()
            idx2, idx3, t2, t3 = h16b.precompute_23_blocks(psi)
            B_flat, B_rho = h16b.compute_B_matrices_ball(t2, t3, idx2, idx3, c1, c2, M)
            conj_idx = build_conj_map(PRIMES_M)
            orbits = build_orbits(M, conj_idx)
            bf_pack = _pack_table_4(B_flat)
            br_pack = _pack_table_4(B_rho)
            print(f"Built ball basis, B_flat/B_rho, and {len(orbits)} orbits in {fmt_ms(perf_counter() - t1)}s", flush=True)

        my_orbits = orbits[shard_k::shard_n]
        print(f"Shard {shard_k}/{shard_n}: processing {len(my_orbits)}/{len(orbits)} orbits", flush=True)

        # Stage A: Build local 2D ball tables (fast q_table uses <=60 inversions per q)
        t2_s = perf_counter()
        prior_items = []
        for r in prior_odd_ps:
            idx_r, tab_r = h16b.build_local_2d_table(psi, r, is_q=False)
            prior_items.append((idx_r, _pack_table_4(tab_r)))
        targ_items = []
        for q in target_qs:
            qi_idx, q_tab = build_local_2d_q_table_fast(psi, q)
            fi_idx, f_tab = h16b.build_local_2d_table(psi, q, is_q=False)
            targ_items.append((qi_idx, _pack_table_4(q_tab), fi_idx, _pack_table_4(f_tab)))
        print(f"Built local 2D ball tables in {fmt_ms(perf_counter() - t2_s)}s", flush=True)

        _G_BF_FLAT = bf_pack
        _G_BR_FLAT = br_pack
        _G_PRIOR_ITEMS = prior_items
        _G_TARG_ITEMS = targ_items
        _G_N_TARG = len(target_qs)

        t_sweep = perf_counter()
        chunks = [(0, my_orbits[0::2]), (1, my_orbits[1::2])]
        with Pool(processes=2) as pool:
            parts = pool.map(_eval_orbit_chunk, chunks)
        dt_sweep = perf_counter() - t_sweep
        print(f"Stage A shard {shard_k}/{shard_n} sweep finished in {fmt_ms(dt_sweep)}s", flush=True)

        # Free Stage A tables
        _G_BF_FLAT = _G_BR_FLAT = _G_PRIOR_ITEMS = _G_TARG_ITEMS = None
        prior_items = targ_items = None
        bf_pack = br_pack = None

        n_t = len(target_qs)
        f_re = [parts[0][0][t] + parts[1][0][t] for t in range(n_t)]
        f_rad = [parts[0][1][t] + parts[1][1][t] for t in range(n_t)]
        r_re = [parts[0][2][t] + parts[1][2][t] for t in range(n_t)]
        r_rad = [parts[0][3][t] + parts[1][3][t] for t in range(n_t)]
        m_rad = [parts[0][4][t] if parts[0][4][t] >= parts[1][4][t] else parts[1][4][t] for t in range(n_t)]

        if args.stage == "a":
            sp = os.path.join(OUT_DIR, f"stage_a_shard_{shard_k}_of_{shard_n}.json")
            with open(sp, "w") as f:
                json.dump({
                    "shard_k": shard_k,
                    "shard_n": shard_n,
                    "n_orbits": len(my_orbits),
                    "n_primes": n_t,
                    "sweep_s": fmt_ms(dt_sweep),
                    "f_re": [str(x) for x in f_re],
                    "f_rad": [str(x) for x in f_rad],
                    "r_re": [str(x) for x in r_re],
                    "r_rad": [str(x) for x in r_rad],
                    "max_mat_rad": [str(x) for x in m_rad],
                }, f)
            print(f"Saved shard checkpoint to {sp}", flush=True)
            return

        # Merge for stage == all
        qw_bounds = {}
        for t in range(n_t):
            q = target_qs[t]
            f_lo, f_hi = ball_interval_S(f_re[t], f_rad[t])
            r_lo, r_hi = ball_interval_S(r_re[t], r_rad[t])
            qw_bounds[q] = (f_lo, f_hi, r_lo, r_hi, f_re[t], f_rad[t], r_re[t], r_rad[t], m_rad[t])
    else:
        with open(stage_a_json) as f:
            sa = json.load(f)
        check(sa["M"] == M and sa["B"] == str(B) and sa["S"] == str(S), "Stage A checkpoint constants mismatch")
        check(sa["n_primes"] == len(target_qs), "Stage A prime count mismatch")
        dt_sweep_s = sa["stage_a_ball_2d_dft_s"]
        qw_bounds = {int(k): tuple(int(x) for x in v) for k, v in sa["qw_bounds"].items()}
        print(f"Loaded Stage A checkpoint ({len(qw_bounds)} primes, sweep_s={dt_sweep_s})", flush=True)
        dt_sweep = 0
        t_sweep = 0

    # Stage B: Exact head deduction + incremental pure-integer complex ball 1D DFT + D2 affine
    n_t = len(target_qs)
    t_head = perf_counter()
    small_odd_ps = [r for r in all_ps_up_to_high if 5 <= r <= DMAX]
    mid_tail_init_ps = [r for r in all_ps_up_to_high if DMAX < r <= Q_LOW]

    f0_small = {}
    small_full = [BALL_ONE] * M
    for r in small_odd_ps:
        rmod = r % M
        arr = [h16b.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR) for c in range(M)]
        f0_small[r] = arr
        for c in range(M):
            small_full[c] = b_mul(small_full[c], arr[c])

    tail_odd = [BALL_ONE] * M
    for r in mid_tail_init_ps:
        rmod = r % M
        for c in range(M):
            tail_odd[c] = b_mul(tail_odd[c], h16b.local_f_1d_ball(r, 0, psi[c][rmod], D_PRIOR))

    small_excl_cache = {(): small_full}
    fv_cache = {}
    base_bkt_cache = {}
    fv_cache = {}
    alpha_cache_S = {}
    h2_cache = {}
    h3_cache = {}
    gen_lo_cache = {}
    gen_hi_cache = {}

    def _dot_re_rad_lo_S(bvec4, tab_c):
        B_val = B
        Bm1_val = BM1
        re_sum = 0
        rad_sum = 0
        for c in range(M):
            br, bi, be, bm = bvec4[c]
            tr, ti, te, _ = tab_c[c]
            tm = (tr if tr >= 0 else -tr) + (ti if ti >= 0 else -ti)
            re_sum += (br * tr - bi * ti) // B_val
            rad_sum += (be * tm + te * bm + be * te + Bm1_val) // B_val + 2
        return fdiv((re_sum - rad_sum) * S, B_val)

    def _get_bvec4(a_d, b_d, ac, bc):
        bkey = (a_d, b_d, ac, bc)
        if bkey not in base_bkt_cache:
            raw = h16b.build_base_1d_bucket_ball(psi, c1, c2, a_d, b_d, ac, bc)
            base_bkt_cache[bkey] = tuple(
                (r, i, e, (r if r >= 0 else -r) + (i if i >= 0 else -i)) for r, i, e in raw
            )
        return base_bkt_cache[bkey]

    rows = []
    for idx_q, q in enumerate(target_qs):
        tq0 = perf_counter()
        f_lo, f_hi, r_lo, r_hi, f_re, f_rad, r_re, r_rad, m_rad = qw_bounds[q]

        dtot_S, dbkt_S, hmap_lo_S, survivors, stats = compute_head_delta_and_survivors_exact(
            q, E_CUT, DMAX, is_prime
        )

        # Compute pure-integer complex ball 1D DFT lower bounds M_d^{(u)}
        # Group divisors d by their odd part odd_items so tab[c] is computed ONCE per odd part!
        qmod = q % M
        fq = [h16b.local_f_1d_q_ball(q, psi[c][qmod]) for c in range(M)]
        tail_q = [b_mul(tail_odd[c], fq[c]) for c in range(M)]

        odd_tab_cache = {}
        mtot_lo_S = {}
        mbkt_lo_S = {}
        for d in dtot_S:
            fac_d = dict(h16.factors(d))
            a_d = fac_d.pop(2, 0)
            b_d = fac_d.pop(3, 0)
            odd_items = tuple(sorted(fac_d.items()))
            if odd_items not in odd_tab_cache:
                odd_primes = tuple(r for r, _ in odd_items)
                if odd_primes not in small_excl_cache:
                    excl = set(odd_primes)
                    tab_s = [BALL_ONE] * M
                    for r in small_odd_ps:
                        if r not in excl:
                            arr = f0_small[r]
                            for c in range(M):
                                tab_s[c] = b_mul(tab_s[c], arr[c])
                    small_excl_cache[odd_primes] = tab_s
                tab_s = small_excl_cache[odd_primes]
                tab = [b_mul(tab_s[c], tail_q[c]) for c in range(M)]
                if odd_items:
                    for r, v in odd_items:
                        if (r, v) not in fv_cache:
                            rmod = r % M
                            fv_cache[(r, v)] = [h16b.local_f_1d_ball(r, v, psi[c][rmod], D_PRIOR) for c in range(M)]
                        arr = fv_cache[(r, v)]
                        for c in range(M):
                            tab[c] = b_mul(tab[c], arr[c])
                odd_tab_cache[odd_items] = tuple(
                    (r, i, e, 0) for r, i, e in tab
                )
            tab_c = odd_tab_cache[odd_items]

            b_dict = {}
            tot_lo = 0
            for u in BUCKETS:
                ac, bc = u
                if (ac < 3 and ac < a_d) or (bc < 2 and bc < b_d):
                    continue
                bvec4 = _get_bvec4(a_d, b_d, ac, bc)
                val_lo = _dot_re_rad_lo_S(bvec4, tab_c)
                if val_lo > 0:
                    b_dict[u] = val_lo
                    tot_lo += val_lo
            mtot_lo_S[d] = tot_lo
            mbkt_lo_S[d] = b_dict

        # Compute exact certified lower bounds on corrections
        corr_flat_lo_S = 0
        corr_rho_lo_S = 0
        for d, x_lo_S in dtot_S.items():
            m_lo_S = mtot_lo_S[d]
            check(x_lo_S <= m_lo_S, f"q={q}, d={d}: x_lo_S={x_lo_S} > m_lo_S={m_lo_S}")
            h_S = hmap_lo_S[d]
            t_flat = fdiv(x_lo_S * (2 * m_lo_S - x_lo_S), S)
            corr_flat_lo_S += fdiv(h_S * t_flat, S)

            bd = dbkt_S[d]
            bm = mbkt_lo_S[d]
            s_r_lo_S = 0
            for u, xu_S in bd.items():
                mu_S = bm.get(u, 0)
                check(xu_S <= mu_S, f"q={q}, d={d}, u={u}: xu_S={xu_S} > mu_S={mu_S}")
                for v, mv_S in bm.items():
                    xv_S = bd.get(v, 0)
                    check(xv_S <= mv_S, f"q={q}, d={d}, v={v}: xv_S={xv_S} > mv_S={mv_S}")
                    if xu_S == 0 and xv_S == 0:
                        continue
                    pair_w_S = fdiv(xu_S * mv_S + mu_S * xv_S - xu_S * xv_S, S)
                    A_uv = u[0] if u[0] > v[0] else v[0]
                    B_uv = u[1] if u[1] > v[1] else v[1]
                    s_r_lo_S += fdiv(RHO_EXACT_LO_S[(A_uv, B_uv)] * pair_w_S, S)
            corr_rho_lo_S += fdiv(h_S * s_r_lo_S, S)

        check(corr_flat_lo_S <= f_hi, f"q={q}: corr_flat_lo_S > qw_flat_hi_S")
        check(corr_rho_lo_S <= r_hi, f"q={q}: corr_rho_lo_S > qw_rho_hi_S")
        q_comb_flat_hi_S = f_hi - corr_flat_lo_S
        q_comb_rho_hi_S = r_hi - corr_rho_lo_S

        # Exact D2 surviving-head affine-line intersection savings on (Z/144Z)^2
        aff_save_lo_S, gen_head_hi_S, aff_head_hi_S, n_imp = compute_affine_savings_exact(
            survivors, alpha_cache_S, h2_cache, h3_cache, gen_lo_cache, gen_hi_cache
        )
        check(aff_save_lo_S <= q_comb_rho_hi_S, f"q={q}: aff_save_lo_S > q_comb_rho_hi_S")
        q_final_hi_S = q_comb_rho_hi_S - aff_save_lo_S

        # Stage charges with directed rounding (charge_den = 51/100)
        stg_qw_rho_hi_S = cdiv(r_hi * 100, 51)
        stg_78_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 4536, 2257) * 100, 51)
        stg_756_hi_S = cdiv(cdiv(q_comb_flat_hi_S * 756, 383) * 100, 51)
        stg_rho_hi_S = cdiv(q_comb_rho_hi_S * 100, 51)
        aff_sav_lo_stg_S = fdiv(aff_save_lo_S * 100, 51)
        stg_fin_hi_S = cdiv(q_final_hi_S * 100, 51)

        rows.append({
            "q": q,
            "qw_flat_lo_S": str(f_lo),
            "qw_flat_hi_S": str(f_hi),
            "qw_flat_width_S": f_hi - f_lo,
            "qw_rho_lo_S": str(r_lo),
            "qw_rho_hi_S": str(r_hi),
            "qw_rho_width_S": r_hi - r_lo,
            "ball_max_mat_rad_B": str(m_rad),
            "corr_flat_lo_S": str(corr_flat_lo_S),
            "corr_rho_lo_S": str(corr_rho_lo_S),
            "q_comb_flat_hi_S": str(q_comb_flat_hi_S),
            "q_comb_rho_hi_S": str(q_comb_rho_hi_S),
            "aff_save_lo_S": str(aff_save_lo_S),
            "q_final_hi_S": str(q_final_hi_S),
            "gen_head_hi_S": str(gen_head_hi_S),
            "aff_head_hi_S": str(aff_head_hi_S),
            "stg_qw_rho_hi_S": str(stg_qw_rho_hi_S),
            "stg_78_hi_S": str(stg_78_hi_S),
            "stg_756_hi_S": str(stg_756_hi_S),
            "stg_rho_hi_S": str(stg_rho_hi_S),
            "aff_sav_lo_stg_S": str(aff_sav_lo_stg_S),
            "stg_fin_hi_S": str(stg_fin_hi_S),
            "n_surv": stats["n_surv"],
            "n_adm": stats["n_adm"],
            "n_bad": stats["n_bad"],
            "n_gen": stats["n_gen"],
            "n_d": len(dtot_S),
            "tail_d_orders": stats["tail_d_orders"],
            "n_pairs_improved": n_imp,
        })

        # Advance tail_odd by f0(q) for subsequent primes
        for c in range(M):
            tail_odd[c] = b_mul(tail_odd[c], h16b.local_f_1d_ball(q, 0, psi[c][qmod], D_PRIOR))

        if (idx_q + 1) % 100 == 0 or (idx_q + 1) == n_t:
            print(f"  Stage B progress: {idx_q + 1}/{n_t} primes (last q={q}, dt={fmt_ms(perf_counter() - tq0)}s, "
                  f"elapsed={fmt_ms(perf_counter() - t_head)}s)", flush=True)

    dt_head = perf_counter() - t_head
    print(f"Stage B pure-integer head + 1D ball DFT + D2 affine finished in {fmt_ms(dt_head)}s")

    # Stage C: Summarize exact integer sums and compare against w17a02_midband_results.json
    def summarize(sub_rows):
        n = len(sub_rows)
        sum_qw_rho = sum(int(r["stg_qw_rho_hi_S"]) for r in sub_rows)
        sum_78 = sum(int(r["stg_78_hi_S"]) for r in sub_rows)
        sum_756 = sum(int(r["stg_756_hi_S"]) for r in sub_rows)
        sum_rho = sum(int(r["stg_rho_hi_S"]) for r in sub_rows)
        sum_aff = sum(int(r["aff_sav_lo_stg_S"]) for r in sub_rows)
        sum_fin = sum(int(r["stg_fin_hi_S"]) for r in sub_rows)
        sum_surv = sum(r["n_surv"] for r in sub_rows)
        max_w_f = max(r["qw_flat_width_S"] for r in sub_rows)
        max_w_r = max(r["qw_rho_width_S"] for r in sub_rows)
        return {
            "n_primes": n,
            "q_min": sub_rows[0]["q"],
            "q_max": sub_rows[-1]["q"],
            "wheel_rho_exact_S": str(sum_qw_rho),
            "wheel_rho_exact_str": fmt_S(sum_qw_rho),
            "deep_78_S": str(sum_78),
            "deep_78_str": fmt_S(sum_78),
            "deep_756_S": str(sum_756),
            "deep_756_str": fmt_S(sum_756),
            "deep_rho_exact_noaff_S": str(sum_rho),
            "deep_rho_exact_noaff_str": fmt_S(sum_rho),
            "aff_save_lo_stg_S": str(sum_aff),
            "aff_save_lo_stg_str": fmt_S(sum_aff),
            "final_S": str(sum_fin),
            "final_str": fmt_S(sum_fin),
            "total_surv": sum_surv,
            "max_qw_flat_width_S": max_w_f,
            "max_qw_rho_width_S": max_w_r,
        }

    r_2k_10k = [r for r in rows if r["q"] <= Q_MID]
    r_10k_15187 = [r for r in rows if r["q"] > Q_MID]
    s_2k_10k = summarize(r_2k_10k)
    s_10k_15187 = summarize(r_10k_15187)
    s_all = summarize(rows)

    # Exact integer sum cross-check
    check(int(s_2k_10k["final_S"]) + int(s_10k_15187["final_S"]) == int(s_all["final_S"]),
          "Sum mismatch between sub-bands and full band")

    # Compare against w17a02_midband_results.json on all 926 primes in (2000, 10000]
    with open(W17A02_JSON) as f:
        w17 = json.load(f)
    w17_rows = {r["q"]: r for r in w17["rows_2000_10000"]}
    check(len(w17_rows) == 926, f"Expected 926 rows in w17a02_midband_results.json, got {len(w17_rows)}")

    all_c128_qw_flat_geq_ball = True
    all_c128_qw_rho_geq_ball = True
    all_c128_fin_geq_ball = True
    n_c128_qw_flat_lt = 0
    n_c128_qw_rho_lt = 0
    n_c128_fin_lt = 0
    min_diff_f = None
    max_diff_f = None
    min_diff_r = None
    max_diff_r = None
    min_diff_fin = None
    max_diff_fin = None

    for r in r_2k_10k:
        q = r["q"]
        wr = w17_rows[q]
        df = int(wr["qw_flat_hi_S"]) - int(r["qw_flat_hi_S"])
        dr = int(wr["qw_rho_hi_S"]) - int(r["qw_rho_hi_S"])
        dfin = int(wr["stg_fin_hi_S"]) - int(r["stg_fin_hi_S"])
        if df < 0:
            all_c128_qw_flat_geq_ball = False
            n_c128_qw_flat_lt += 1
        if dr < 0:
            all_c128_qw_rho_geq_ball = False
            n_c128_qw_rho_lt += 1
        if dfin < 0:
            all_c128_fin_geq_ball = False
            n_c128_fin_lt += 1
        min_diff_f = df if min_diff_f is None else min(min_diff_f, df)
        max_diff_f = df if max_diff_f is None else max(max_diff_f, df)
        min_diff_r = dr if min_diff_r is None else min(min_diff_r, dr)
        max_diff_r = dr if max_diff_r is None else max(max_diff_r, dr)
        min_diff_fin = dfin if min_diff_fin is None else min(min_diff_fin, dfin)
        max_diff_fin = dfin if max_diff_fin is None else max(max_diff_fin, dfin)

    w17_2k_10k_fin_S = int(w17["summary_2000_10000"]["final_S"])
    w16_10k_17483_S = 42417 * (10 ** 18)  # 0.042417 * S
    w17_ref_combined_S = w17_2k_10k_fin_S + w16_10k_17483_S
    diff_2k_10k_S = int(s_2k_10k["final_S"]) - w17_2k_10k_fin_S
    diff_10k_S = int(s_10k_15187["final_S"]) - w16_10k_17483_S
    diff_all_S = int(s_all["final_S"]) - w17_ref_combined_S

    w17_comparison = {
        "w17_2000_10000_final_S": str(w17_2k_10k_fin_S),
        "w17_2000_10000_final_str": fmt_S(w17_2k_10k_fin_S),
        "w16_10000_17483_approx_S": str(w16_10k_17483_S),
        "w16_10000_17483_approx_str": fmt_S(w16_10k_17483_S),
        "w17_combined_ref_S": str(w17_ref_combined_S),
        "w17_combined_ref_str": fmt_S(w17_ref_combined_S),
        "delta_ball_minus_w17_2000_10000_S": str(diff_2k_10k_S),
        "delta_ball_minus_w17_2000_10000_str": fmt_S(diff_2k_10k_S),
        "delta_ball_10000_15187_minus_w16_10000_17483_S": str(diff_10k_S),
        "delta_ball_10000_15187_minus_w16_10000_17483_str": fmt_S(diff_10k_S),
        "delta_ball_all_minus_w17_combined_S": str(diff_all_S),
        "delta_ball_all_minus_w17_combined_str": fmt_S(diff_all_S),
        "all_c128_qw_flat_geq_ball": all_c128_qw_flat_geq_ball,
        "all_c128_qw_rho_geq_ball": all_c128_qw_rho_geq_ball,
        "all_c128_stg_fin_geq_ball": all_c128_fin_geq_ball,
        "n_c128_qw_flat_lt_ball": n_c128_qw_flat_lt,
        "n_c128_qw_rho_lt_ball": n_c128_qw_rho_lt,
        "n_c128_stg_fin_lt_ball": n_c128_fin_lt,
        "min_diff_qw_flat_c128_minus_ball_S": str(min_diff_f),
        "max_diff_qw_flat_c128_minus_ball_S": str(max_diff_f),
        "min_diff_qw_rho_c128_minus_ball_S": str(min_diff_r),
        "max_diff_qw_rho_c128_minus_ball_S": str(max_diff_r),
        "min_diff_stg_fin_c128_minus_ball_S": str(min_diff_fin),
        "max_diff_stg_fin_c128_minus_ball_S": str(max_diff_fin),
    }

    total_dt = perf_counter() - t_start
    script_sha = sha256_file(os.path.abspath(__file__))
    out_json = os.path.join(OUT_DIR, "w19a04_upper_mid_results.json")

    payload = {
        "task": "Wave 19A-04 Mid-Band (2000, 15187) Pure-Integer Ball DFT Closure + D2 Gap Seal",
        "script": os.path.abspath(__file__),
        "script_sha256": script_sha,
        "constants": {
            "M": M,
            "primes_M": PRIMES_M,
            "B": str(B),
            "S": str(S),
            "E_CUT": E_CUT,
            "DMAX": DMAX,
            "Q_LOW": Q_LOW,
            "Q_MID": Q_MID,
            "Q_HIGH_exclusive": Q_HIGH,
            "D_PRIOR": "20/17",
            "DELTA": "3/20",
            "CHARGE_DEN": "51/100",
            "D0": "5184/2257",
            "CAP_78": "4536/2257",
            "MAX_RHO": "756/383",
            "zero_numpy": True,
            "zero_complex128": True,
            "zero_float_in_bounds": True,
            "zero_bare_asserts": True,
        },
        "runtime": {
            "stage_a_ball_2d_dft_s": dt_sweep_s if args.stage == "b" else fmt_ms(dt_sweep),
            "stage_b_head_1d_ball_aff_s": fmt_ms(dt_head),
            "total_s": fmt_ms(total_dt),
        },
        "summary_2000_10000": s_2k_10k,
        "summary_10000_15187": s_10k_15187,
        "summary_2000_15187": s_all,
        "w17_comparison": w17_comparison,
        "rows_2000_15187": rows,
    }
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)
    json_sha = sha256_file(out_json)

    print("\n=== WAVE 19A-04 EXACT CERTIFIED TOTALS (scale S = 10^24, B = 10^40) ===")
    print(f"(2000, 10000]  ({s_2k_10k['n_primes']:3d} primes): final = {s_2k_10k['final_str']}  (S={s_2k_10k['final_S']})")
    print(f"  wheel={s_2k_10k['wheel_rho_exact_str']} | noaff={s_2k_10k['deep_rho_exact_noaff_str']} | aff_sav={s_2k_10k['aff_save_lo_stg_str']}")
    print(f"(10000, 15187) ({s_10k_15187['n_primes']:3d} primes): final = {s_10k_15187['final_str']}  (S={s_10k_15187['final_S']})")
    print(f"  wheel={s_10k_15187['wheel_rho_exact_str']} | noaff={s_10k_15187['deep_rho_exact_noaff_str']} | aff_sav={s_10k_15187['aff_save_lo_stg_str']}")
    print(f"(2000, 15187)  ({s_all['n_primes']:4d} primes): final = {s_all['final_str']}  (S={s_all['final_S']})")
    print(f"  wheel={s_all['wheel_rho_exact_str']} | noaff={s_all['deep_rho_exact_noaff_str']} | aff_sav={s_all['aff_save_lo_stg_str']}")
    print("\n=== COMPARISON VS WAVE 17 / WAVE 16 ===")
    print(f"w17 (2000, 10000]     : {fmt_S(w17_2k_10k_fin_S)}  (ball - w17 = {fmt_S(diff_2k_10k_S)})")
    print(f"w16 (10000, 17483)    : {fmt_S(w16_10k_17483_S)}  (ball_15187 - w16 = {fmt_S(diff_10k_S)})")
    print(f"combined ref 0.280247 : {fmt_S(w17_ref_combined_S)}  (ball - ref = {fmt_S(diff_all_S)})")
    print(f"c128 >= ball (qw_flat): {all_c128_qw_flat_geq_ball} (lt={n_c128_qw_flat_lt}, min={min_diff_f}, max={max_diff_f})")
    print(f"c128 >= ball (qw_rho) : {all_c128_qw_rho_geq_ball} (lt={n_c128_qw_rho_lt}, min={min_diff_r}, max={max_diff_r})")
    print(f"c128 >= ball (stg_fin): {all_c128_fin_geq_ball} (lt={n_c128_fin_lt}, min={min_diff_fin}, max={max_diff_fin})")
    print(f"\nScript SHA-256: {script_sha}")
    print(f"JSON   SHA-256: {json_sha}")
    print(f"Total runtime : {fmt_ms(total_dt)}s")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
