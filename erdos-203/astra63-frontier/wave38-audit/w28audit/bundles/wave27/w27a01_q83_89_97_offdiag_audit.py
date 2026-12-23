#!/usr/bin/env python3
"""Wave 27A-01: Complete off-diag (v_q1 * v_q2 - 1) S x S multiset audit
for q = 83, 89, 97 at CUTOFF = 30,000,000 (closing the diag-only caveat in W26B-04).

Joint D_{5,7} = 20/17, exact int / fractions.Fraction only (0 floats, 0 bare asserts,
runnable under `python3 -O`), deterministic Miller-Rabin (exact < 3.317 * 10^24).

For each q in [83, 89, 97] at CUTOFF = 30,000,000:
1. Enumerates survivors with deterministic Miller-Rabin and verifies exact bit-for-bit
   parity with W26B-04 on n_gen, n_adm, n_bad, n_surv, vq_counts, diag_excess_mb,
   diag_gen_mb_lo_S, and diag_dp1_aff_hi_S.
2. Computes exact off_excess_dp1_hi (S x S, sum_{p1 != p2} (v_q1*v_q2 - 1) * comb_dp1_hi),
   off_excess_mb_hi, diag_wp_excess_dp1_aff_hi, diag_wp_excess_mb_hi, and
   diag_excess_mb_ceil_S.
   Note: Only pairs with v_q1 * v_q2 > 1 contribute to off-diagonal excess
   (at least one of p1, p2 has v_q >= 2); we partition ALL such unordered pairs
   (ge2 x ge2 with idx1 < idx2, and ge2 x eq1) with mult = 2 so every ordered
   pair (p1, p2) with p1 != p2 is counted with zero omissions and zero duplicates.
3. Reports updated w_p (mb_diag + off_dp1) bound (plus tightened dp1_diag + off_dp1),
   exact delta vs W24A-04 Model B (S = 10^24), and exact increment off_dp1 relative
   to W26B-04's diag-only w_p values.
4. Saves w27a01_q83_89_97_offdiag_audit_results.json with SHA-256 digests.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys

W17_DIR = "/working_dir/c_f1747e554a7d588a/wave17_pkg/03_cardinality_free_wave17"
W15B03_DIR = "/working_dir/c_57752a0240576781/master/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
W21A02_DIR = "/working_dir/c_f1747e554a7d588a/wave21_release_stage/W21A-02_modelb_heavy16"
W22B02_DIR = "/working_dir/c_28d18e75fed0cd96"
RHO_JSON = "/working_dir/c_f1747e554a7d588a/wave18_council/rho_table.json"
W26B04_JSON = "/working_dir/c_bbf8144bac8fe8b2/w26b04_q83_89_97_modelb_30m_results.json"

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
D0 = F(5184, 2257)
D_PRIOR = F(20, 17)
M_WHEEL = 385            # 5 * 7 * 11
S = 10 ** 24
CUTOFF = 30_000_000

SMALL_PRIMES = tuple(h16.primes_upto(1000))
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3_317_044_064_679_887_385_961_981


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
        d["vs_ref_pct"] = w21.fmt_pct_num(scaled_int - ref_S, ref_S, 4)
    return d


def enumerate_survivors_mr(q, M, cutoff):
    """Exact survivor enumeration matching W26B-04 bit-for-bit using deterministic MR."""
    survivors = []
    n_gen = 0
    n_adm = 0
    n_bad = 0
    n_bad_c1 = 0
    n_bad_c2 = 0

    for e, fac in h16.smooth_orders(q, cutoff):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        v5, v7 = v.get(5, 0), v.get(7, 0)
        bs = h16.branches(a, b)
        n_gen += len(bs)
        k_bad = 0
        has_57 = (v5 > 0) or (v7 > 0)
        odd_w_ge11 = F(1)
        for r, _ in fac:
            if r >= 11:
                odd_w_ge11 *= D_PRIOR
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
        if k_bad:
            if has_57:
                n_bad_c2 += k_bad
            else:
                n_bad_c1 += k_bad

    stats = {
        "n_gen": n_gen,
        "n_adm": n_adm,
        "n_bad": n_bad,
        "n_bad_c1_coprime35": n_bad_c1,
        "n_bad_c2_div5or7": n_bad_c2,
        "n_surv": len(survivors),
    }
    return survivors, stats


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


def compute_wp_excess_sxs_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache):
    """Exact S=10^24 Model B computation of:
      - ALL diagonal pairs (for parity vs W26B-04 diag_gen_mb_lo_S / diag_dp1_aff_hi_S
        and exact diag_wp_excess_dp1_aff_hi_S / diag_wp_excess_mb_hi_S)
      - ALL off-diagonal pairs with v_q1 * v_q2 > 1 (partitioned cleanly as
        (ge2 x ge2, idx1 < idx2) U (ge2 x eq1), each unordered pair weighted mult=2).
    Produces bit-for-bit identical integers to iterating over all S x S pairs.
    """
    rho_int = {k: (v.numerator, v.denominator) for k, v in rho_map.items()}
    d0_num, d0_den = D0.numerator, D0.denominator
    q_pows = [q ** v for v in range(30)]
    p2_pows = [1 << k for k in range(40)]
    p3_pows = [3 ** k for k in range(30)]

    items = []
    by_grad_all = defaultdict(list)
    by_grad_ge2 = defaultdict(list)
    by_grad_eq1 = defaultdict(list)

    for idx, (p, e, i, a, b, fac, odd_w) in enumerate(survivors):
        g2 = aff.normalize_grad(aff.get_gradient(p, e, 2, 4))
        g3 = aff.normalize_grad(aff.get_gradient(p, e, 3, 2))
        odd_dict = {r: k for r, k in fac if r >= 5}
        vq = v_p(e, q)
        dirs = {r: w21.get_direction_at_prime_power(p, e, r, vr) for r, vr in odd_dict.items()}
        it = (idx, g2, g3, a, b, odd_dict, vq, dirs)
        items.append(it)
        gk = (g2, g3)
        by_grad_all[gk].append(it)
        if vq >= 2:
            by_grad_ge2[gk].append(it)
        else:
            by_grad_eq1[gk].append(it)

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

    def eval_pair(it1, it2, mult, num_n, an, aff_base_den):
        _, _, _, a1, b1, od1, vq1, d1 = it1
        _, _, _, a2, b2, od2, vq2, d2 = it2

        A = a1 if a1 >= a2 else a2
        B_exp = b1 if b1 >= b2 else b2
        rn, rd = rho_int[(A if A < 4 else 4, B_exp if B_exp < 2 else 2)]
        den23 = p2_pows[A] * p3_pows[B_exp]
        tail_den = p2_pows[A - 4 if A > 4 else 0] * p3_pows[B_exp - 2 if B_exp > 2 else 0]
        aff_den = aff_base_den * tail_den

        den_odd = q_pows[vq1 + vq2]
        has_57 = False
        n_ge11 = 0
        rat_num = 1
        rat_den = 1
        if od1 or od2:
            if od1:
                for r, vx in od1.items():
                    vy = od2.get(r, 0)
                    mx = vx if vx >= vy else vy
                    den_odd *= r ** mx
                    if r == 5 or r == 7:
                        has_57 = True
                    else:
                        n_ge11 += 1
                    if vy:
                        g_a, g_b, m_a = d1[r]
                        h_a, h_b, m_b = d2[r]
                        mt = m_a if m_a <= m_b else m_b
                        det = (g_a * h_b - h_a * g_b) % mt
                        g_det = gcd(det, mt)
                        rat_num *= g_det
                        rat_den *= mt
            if od2:
                for r, vy in od2.items():
                    if r not in od1:
                        den_odd *= r ** vy
                        if r == 5 or r == 7:
                            has_57 = True
                        else:
                            n_ge11 += 1

        n_mb_d = n_ge11 + (1 if has_57 else 0)
        if n_mb_d == 0:
            mb_lo = mult * (S // den_odd)
            mb_hi = mult * ((S + den_odd - 1) // den_odd)
            dp1_hi = mb_hi
        else:
            mb_num_S = mult * (20 ** n_mb_d) * S
            mb_den = (17 ** n_mb_d) * den_odd
            mb_lo = mb_num_S // mb_den
            mb_hi = (mb_num_S + mb_den - 1) // mb_den
            dp1_num_S = mult * S
            dp1_hi = (dp1_num_S + den_odd - 1) // den_odd

        gen_mb_lo = (mb_lo * rn) // (rd * den23)
        gen_mb_hi = (mb_hi * rn + rd * den23 - 1) // (rd * den23)
        aff_mb_hi = (mb_hi * an * num_n + aff_den - 1) // aff_den
        aff_used_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi
        if rat_num < rat_den:
            comb_mb_hi = (aff_used_mb_hi * rat_num + rat_den - 1) // rat_den
        else:
            comb_mb_hi = aff_mb_hi if aff_mb_hi < gen_mb_lo else gen_mb_hi

        gen_dp1_hi = (dp1_hi * rn + rd * den23 - 1) // (rd * den23)
        aff_dp1_hi = (dp1_hi * an * num_n + aff_den - 1) // aff_den
        raw_dp1_hi = aff_dp1_hi if aff_dp1_hi < gen_dp1_hi else gen_dp1_hi
        if rat_num < rat_den:
            comb_dp1_hi = (raw_dp1_hi * rat_num + rat_den - 1) // rat_den
        else:
            comb_dp1_hi = raw_dp1_hi

        if comb_dp1_hi > comb_mb_hi:
            comb_dp1_hi = comb_mb_hi

        return gen_mb_lo, gen_mb_hi, comb_mb_hi, comb_dp1_hi

    tot_diag_gen_mb_lo = 0
    tot_diag_dp1_aff_hi = 0
    tot_diag_wp_excess_dp1_aff_hi = 0
    tot_diag_wp_excess_mb_hi = 0

    tot_off_wp_excess_dp1_hi = 0
    tot_off_wp_excess_mb_hi = 0
    n_off_pairs_wp_excess = 0

    # 1) All diagonal pairs
    for (g2, g3), lst in by_grad_all.items():
        sz2, sz3, alpha_H = get_alpha_H(g2, g2, g3, g3)
        num_n = sz2 * sz3
        an = alpha_H.numerator * d0_num
        ad = alpha_H.denominator * d0_den
        aff_base_den = ad * 20736
        for it in lst:
            gen_mb_lo, gen_mb_hi, comb_mb_hi, comb_dp1_hi = eval_pair(it, it, 1, num_n, an, aff_base_den)
            tot_diag_gen_mb_lo += gen_mb_lo
            tot_diag_dp1_aff_hi += comb_dp1_hi
            vq1 = it[6]
            if vq1 >= 2:
                exc_mult = vq1 * (vq1 - 1)
                tot_diag_wp_excess_dp1_aff_hi += exc_mult * comb_dp1_hi
                tot_diag_wp_excess_mb_hi += exc_mult * gen_mb_hi

    # 2) Off-diagonal unordered pairs: ge2 x ge2 (idx1 < idx2)
    grad_ge2_keys = list(by_grad_ge2.keys())
    for i1, gk1 in enumerate(grad_ge2_keys):
        g2, g3 = gk1
        lst1 = by_grad_ge2[gk1]
        for i2 in range(i1, len(grad_ge2_keys)):
            gk2 = grad_ge2_keys[i2]
            g2p, g3p = gk2
            lst2 = by_grad_ge2[gk2]
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an = alpha_H.numerator * d0_num
            ad = alpha_H.denominator * d0_den
            aff_base_den = ad * 20736
            same_grp = (i1 == i2)
            for ii, it1 in enumerate(lst1):
                j_start = ii + 1 if same_grp else 0
                lst_other = lst1 if same_grp else lst2
                for jj in range(j_start, len(lst_other)):
                    it2 = lst_other[jj]
                    _, _, comb_mb_hi, comb_dp1_hi = eval_pair(it1, it2, 2, num_n, an, aff_base_den)
                    wp_mult = it1[6] * it2[6]
                    require(wp_mult > 1, "ge2 x ge2 pair must have wp_mult > 1")
                    n_off_pairs_wp_excess += 2
                    tot_off_wp_excess_dp1_hi += (wp_mult - 1) * comb_dp1_hi
                    tot_off_wp_excess_mb_hi += (wp_mult - 1) * comb_mb_hi

    # 3) Off-diagonal unordered pairs: ge2 x eq1 (always distinct)
    for gk1, lst1 in by_grad_ge2.items():
        g2, g3 = gk1
        for gk2, lst2 in by_grad_eq1.items():
            g2p, g3p = gk2
            sz2, sz3, alpha_H = get_alpha_H(g2, g2p, g3, g3p)
            num_n = sz2 * sz3
            an = alpha_H.numerator * d0_num
            ad = alpha_H.denominator * d0_den
            aff_base_den = ad * 20736
            for it1 in lst1:
                for it2 in lst2:
                    _, _, comb_mb_hi, comb_dp1_hi = eval_pair(it1, it2, 2, num_n, an, aff_base_den)
                    wp_mult = it1[6] * it2[6]
                    require(wp_mult > 1, "ge2 x eq1 pair must have wp_mult > 1")
                    n_off_pairs_wp_excess += 2
                    tot_off_wp_excess_dp1_hi += (wp_mult - 1) * comb_dp1_hi
                    tot_off_wp_excess_mb_hi += (wp_mult - 1) * comb_mb_hi

    # Exact combinatorial count sanity check: ordered pairs with vq1*vq2 > 1
    n_ge2 = sum(len(v) for v in by_grad_ge2.values())
    n_eq1 = sum(len(v) for v in by_grad_eq1.values())
    expected_n_off = n_ge2 * (n_ge2 - 1) + 2 * n_ge2 * n_eq1
    require(n_off_pairs_wp_excess == expected_n_off,
            f"q={q} n_off_pairs_wp_excess mismatch: {n_off_pairs_wp_excess} != {expected_n_off}")

    return {
        "n_ge2": n_ge2,
        "n_eq1": n_eq1,
        "expected_n_off_pairs_wp_excess": expected_n_off,
        "n_off_pairs_wp_excess": n_off_pairs_wp_excess,
        "diag_gen_mb_lo_S": tot_diag_gen_mb_lo,
        "diag_dp1_aff_hi_S": tot_diag_dp1_aff_hi,
        "diag_wp_excess_dp1_aff_hi_S": tot_diag_wp_excess_dp1_aff_hi,
        "diag_wp_excess_mb_hi_S": tot_diag_wp_excess_mb_hi,
        "off_wp_excess_dp1_hi_S": tot_off_wp_excess_dp1_hi,
        "off_wp_excess_mb_hi_S": tot_off_wp_excess_mb_hi,
    }


def run_for_q(q, rho_map, w26_row, alpha_cache, h2_cache, h3_cache):
    t0 = perf_counter()
    e30 = w26_row["extended_30M"]
    w24a04_q_S = int(w26_row["baselines"]["W24A04_ModelB"]["S"])
    w21_q_S = int(w26_row["baselines"]["W21A02_ModelB"]["S"])
    w26_ip_b = e30["e2_bounds"]["Ip_dp1_all_sxs_exact_full_diag_sub"]
    w26_wp_diag_b = e30["e2_bounds"]["wp_multiset_dp1_exact_full_diag_sub"]
    m2_ip_S = int(w26_ip_b["M2_eff"]["exact_S"])
    w26_ip_S = int(w26_ip_b["C2_times_E_e2_ceil_S"])
    w26_wp_diag_S = int(w26_wp_diag_b["C2_times_E_e2_ceil_S"])

    lem_c2 = w22.factorial_lemma_params(q, DELTA, 2)["C_t"]
    half_q2 = F(q * q, 2)
    require(frac_str(lem_c2) == w26_row["C_2"]["exact"], f"q={q} C_2 mismatch")

    print("=" * 100)
    print(f"WAVE 27A-01: q = {q} | CUTOFF = {CUTOFF:,d} | W24A-04 = {fmt_dec_S(w24a04_q_S)}")
    print("=" * 100, flush=True)

    survivors, stats = enumerate_survivors_mr(q, M_WHEEL, CUTOFF)
    t_enum = perf_counter()
    for k in ("n_gen", "n_adm", "n_bad", "n_bad_c1_coprime35", "n_bad_c2_div5or7", "n_surv"):
        require(stats[k] == int(e30["stats"][k]), f"q={q} stats[{k}] mismatch vs W26B-04")
    print(f"  [Enum] n_surv={stats['n_surv']:,d} (EXACT match vs W26B-04, {t_enum - t0:.2f}s)", flush=True)

    vq_info = compute_vq_excess_modelb(q, survivors, rho_map)
    require(vq_info["vq_counts"] == e30["vq_analysis"]["vq_counts"], f"q={q} vq_counts mismatch")
    require(vq_info["n_vq_ge_2"] == int(e30["vq_analysis"]["n_vq_ge_2"]), f"q={q} n_vq_ge_2 mismatch")
    require(frac_str(vq_info["diag_excess_mb"]) == e30["vq_analysis"]["diag_excess_mb"]["exact"],
            f"q={q} diag_excess_mb mismatch vs W26B-04")
    exc_diag_mb_ceil_S = w21.ceil_S_frac(vq_info["diag_excess_mb"])
    require(m2_ip_S + exc_diag_mb_ceil_S == int(w26_wp_diag_b["M2_eff"]["exact_S"]),
            f"q={q} W26B-04 diag-only M2_eff mismatch")

    sxs_exc = compute_wp_excess_sxs_exact(q, survivors, rho_map, alpha_cache, h2_cache, h3_cache)
    t_sxs = perf_counter()
    require(sxs_exc["diag_gen_mb_lo_S"] == int(e30["m2_decomposition"]["diag_gen_mb_lo"]["exact_S"]),
            f"q={q} diag_gen_mb_lo_S mismatch vs W26B-04")
    require(sxs_exc["diag_dp1_aff_hi_S"] == int(e30["m2_decomposition"]["diag_dp1_aff_hi"]["exact_S"]),
            f"q={q} diag_dp1_aff_hi_S mismatch vs W26B-04")
    print(f"  [SxS]  n_ge2={sxs_exc['n_ge2']}, n_off_pairs_wp_excess={sxs_exc['n_off_pairs_wp_excess']:,d} "
          f"(EXACT diag parity vs W26B-04, {t_sxs - t_enum:.2f}s)", flush=True)

    def eval_bound(m2_eff_S):
        m2_fr = F(m2_eff_S, S)
        e2_fr = half_q2 * m2_fr
        chg_fr = lem_c2 * e2_fr
        chg_ceil_S = w21.ceil_S_frac(chg_fr)
        diff_vs_w24_S = chg_ceil_S - w24a04_q_S
        diff_vs_w21_S = chg_ceil_S - w21_q_S
        diff_vs_w26_diag_S = chg_ceil_S - w26_wp_diag_S
        return {
            "M2_eff": pack_S(m2_eff_S, None, 8),
            "E_e2_upper": pack_frac(e2_fr, None, 6),
            "C2_times_E_e2_upper": pack_frac(chg_fr, F(w24a04_q_S, S), 12),
            "C2_times_E_e2_ceil_S": str(chg_ceil_S),
            "C2_times_E_e2_ceil_dec12": fmt_dec_S(chg_ceil_S, S, 12),
            "delta_vs_W24A04_S": str(diff_vs_w24_S),
            "delta_vs_W24A04_dec12": fmt_dec_S(diff_vs_w24_S, S, 12),
            "delta_vs_W24A04_pct": w21.fmt_pct_num(diff_vs_w24_S, w24a04_q_S, 4),
            "delta_vs_W21A02_S": str(diff_vs_w21_S),
            "delta_vs_W21A02_pct": w21.fmt_pct_num(diff_vs_w21_S, w21_q_S, 4),
            "increment_vs_W26B04_diag_only_S": str(diff_vs_w26_diag_S),
            "increment_vs_W26B04_diag_only_dec12": fmt_dec_S(diff_vs_w26_diag_S, S, 12),
            "beats_W24A04_ModelB": bool(chg_ceil_S < w24a04_q_S),
        }

    exc_off_dp1_S = sxs_exc["off_wp_excess_dp1_hi_S"]
    exc_diag_dp1_aff_S = sxs_exc["diag_wp_excess_dp1_aff_hi_S"]

    m2_wp_mb_diag_plus_off_S = m2_ip_S + exc_diag_mb_ceil_S + exc_off_dp1_S
    m2_wp_dp1_diag_plus_off_S = m2_ip_S + exc_diag_dp1_aff_S + exc_off_dp1_S

    b_ip = eval_bound(m2_ip_S)
    b_wp_diag_only = eval_bound(m2_ip_S + exc_diag_mb_ceil_S)
    b_wp_mb_plus_off = eval_bound(m2_wp_mb_diag_plus_off_S)
    b_wp_dp1_plus_off = eval_bound(m2_wp_dp1_diag_plus_off_S)

    require(int(b_ip["C2_times_E_e2_ceil_S"]) == w26_ip_S, f"q={q} I_p parity mismatch")
    require(int(b_wp_diag_only["C2_times_E_e2_ceil_S"]) == w26_wp_diag_S, f"q={q} diag-only w_p parity mismatch")

    print(f"  [EXC]  diag_excess_mb_ceil_S = {exc_diag_mb_ceil_S} ({fmt_dec_S(exc_diag_mb_ceil_S, S, 12)})")
    print(f"  [EXC]  off_excess_dp1_hi_S   = {exc_off_dp1_S} ({fmt_dec_S(exc_off_dp1_S, S, 12)})")
    print(f"  [EXC]  diag_excess_dp1_aff_S = {exc_diag_dp1_aff_S} ({fmt_dec_S(exc_diag_dp1_aff_S, S, 12)})")
    print(f"  [w_p]  W26B-04 diag-only     = {b_wp_diag_only['C2_times_E_e2_ceil_dec12']}")
    print(f"  [w_p]  mb_diag + off_dp1     = {b_wp_mb_plus_off['C2_times_E_e2_ceil_dec12']} "
          f"(inc vs W26B-04: +{b_wp_mb_plus_off['increment_vs_W26B04_diag_only_dec12']} | "
          f"vs W24A-04: {b_wp_mb_plus_off['delta_vs_W24A04_dec12']} / {b_wp_mb_plus_off['delta_vs_W24A04_pct']})")
    print(f"  [w_p]  dp1_diag + off_dp1    = {b_wp_dp1_plus_off['C2_times_E_e2_ceil_dec12']} "
          f"(inc vs W26B-04: {b_wp_dp1_plus_off['increment_vs_W26B04_diag_only_dec12']} | "
          f"vs W24A-04: {b_wp_dp1_plus_off['delta_vs_W24A04_dec12']} / {b_wp_dp1_plus_off['delta_vs_W24A04_pct']})\n",
          flush=True)

    return {
        "q": q,
        "runtime_ms": int((perf_counter() - t0) * 1000),
        "C_2": pack_frac(lem_c2, places=12),
        "half_q2": frac_str(half_q2),
        "stats": stats,
        "parity_vs_W26B04": "EXACT_BIT_FOR_BIT_MATCH",
        "baselines": {
            "W24A04_ModelB_S": str(w24a04_q_S),
            "W24A04_ModelB_dec12": fmt_dec_S(w24a04_q_S, S, 12),
            "W26B04_Ip_S": str(w26_ip_S),
            "W26B04_Ip_dec12": fmt_dec_S(w26_ip_S, S, 12),
            "W26B04_wp_diag_only_S": str(w26_wp_diag_S),
            "W26B04_wp_diag_only_dec12": fmt_dec_S(w26_wp_diag_S, S, 12),
            "W26B04_Ip_M2_eff_S": str(m2_ip_S),
        },
        "vq_analysis": {
            "vq_counts": vq_info["vq_counts"],
            "n_vq_ge_2": vq_info["n_vq_ge_2"],
            "n_ge2": sxs_exc["n_ge2"],
            "n_eq1": sxs_exc["n_eq1"],
            "n_off_pairs_wp_excess": sxs_exc["n_off_pairs_wp_excess"],
            "diag_excess_mb": pack_frac(vq_info["diag_excess_mb"], places=12),
            "diag_excess_mb_ceil_S": str(exc_diag_mb_ceil_S),
            "diag_excess_mb_ceil_dec12": fmt_dec_S(exc_diag_mb_ceil_S, S, 12),
            "diag_wp_excess_dp1_aff_hi": pack_S(exc_diag_dp1_aff_S, None, 12),
            "diag_wp_excess_mb_hi": pack_S(sxs_exc["diag_wp_excess_mb_hi_S"], None, 12),
            "off_excess_dp1_hi": pack_S(exc_off_dp1_S, None, 12),
            "off_excess_mb_hi": pack_S(sxs_exc["off_wp_excess_mb_hi_S"], None, 12),
            "total_excess_mb_diag_plus_off_dp1": pack_S(exc_diag_mb_ceil_S + exc_off_dp1_S, None, 12),
            "total_excess_dp1_diag_plus_off": pack_S(exc_diag_dp1_aff_S + exc_off_dp1_S, None, 12),
        },
        "bounds": {
            "Ip_exact_full_diag_sub": b_ip,
            "wp_diag_only_mb_exact_full_diag_sub": b_wp_diag_only,
            "wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub": b_wp_mb_plus_off,
            "wp_multiset_dp1_diag_plus_off_exact_full_diag_sub": b_wp_dp1_plus_off,
        },
    }


def main():
    t_start = perf_counter()
    print("=" * 100)
    print("WAVE 27A-01: OFF-DIAG (v_q1*v_q2 - 1) S x S MULTISET AUDIT FOR q = 83, 89, 97 AT 30M")
    print("Guarantees: 0 floats | 0 bare asserts | python3 -O | exact S = 10^24 integers & Fractions")
    print("=" * 100, flush=True)

    rho_map, _, _ = w21.verify_and_build_lambda(RHO_JSON)
    w26_j = json.loads(Path(W26B04_JSON).read_text(encoding="utf-8"))

    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}

    results_by_q = {}
    sum_w24_S = 0
    sum_w26_ip_S = 0
    sum_w26_wp_diag_S = 0
    sum_wp_mb_off_S = 0
    sum_wp_dp1_off_S = 0
    sum_off_exc_S = 0
    sum_diag_exc_mb_S = 0

    for q in QS:
        rq = run_for_q(q, rho_map, w26_j["results_by_q"][str(q)], alpha_cache, h2_cache, h3_cache)
        results_by_q[str(q)] = rq
        sum_w24_S += int(rq["baselines"]["W24A04_ModelB_S"])
        sum_w26_ip_S += int(rq["baselines"]["W26B04_Ip_S"])
        sum_w26_wp_diag_S += int(rq["baselines"]["W26B04_wp_diag_only_S"])
        sum_wp_mb_off_S += int(rq["bounds"]["wp_multiset_mb_diag_plus_off_dp1_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        sum_wp_dp1_off_S += int(rq["bounds"]["wp_multiset_dp1_diag_plus_off_exact_full_diag_sub"]["C2_times_E_e2_ceil_S"])
        sum_off_exc_S += int(rq["vq_analysis"]["off_excess_dp1_hi"]["exact_S"])
        sum_diag_exc_mb_S += int(rq["vq_analysis"]["diag_excess_mb_ceil_S"])

    total_ms = int((perf_counter() - t_start) * 1000)

    out_dir = Path("/working_dir/c_ac9b227e814de4bb")
    script_path = Path(__file__).resolve()
    json_path = out_dir / "w27a01_q83_89_97_offdiag_audit_results.json"

    payload = {
        "wave": "27A-01",
        "title": "Complete off-diag (v_q1*v_q2 - 1) S x S multiset audit for q = 83, 89, 97 at CUTOFF = 30,000,000",
        "arithmetic": "Exact int / fractions.Fraction only (0 floats, python3 -O, 0 bare asserts)",
        "total_runtime_ms": total_ms,
        "parameters": {
            "qs": list(QS),
            "cutoff_e": CUTOFF,
            "D_prior": frac_str(D_PRIOR),
            "D0": frac_str(D0),
            "delta": frac_str(DELTA),
            "M_wheel": M_WHEEL,
            "S": str(S),
            "MR_limit": str(MR_LIMIT),
            "MR_bases": list(MR_BASES),
        },
        "references": {
            "w26b04_script": "/working_dir/c_bbf8144bac8fe8b2/w26b04_q83_89_97_modelb_30m.py",
            "w26b04_results_json": W26B04_JSON,
            "w26b04_results_sha256": sha256_file(W26B04_JSON),
            "w26b03_script": "/working_dir/c_307562a62425f627/w26b03_q73_79_modelb_30m.py",
        },
        "results_by_q": results_by_q,
        "aggregate_q83_89_97": {
            "W24A04_ModelB_sum_S": str(sum_w24_S),
            "W24A04_ModelB_sum_dec12": fmt_dec_S(sum_w24_S, S, 12),
            "W26B04_Ip_sum_S": str(sum_w26_ip_S),
            "W26B04_Ip_sum_dec12": fmt_dec_S(sum_w26_ip_S, S, 12),
            "W26B04_wp_diag_only_sum_S": str(sum_w26_wp_diag_S),
            "W26B04_wp_diag_only_sum_dec12": fmt_dec_S(sum_w26_wp_diag_S, S, 12),
            "wp_mb_diag_plus_off_dp1_sum_S": str(sum_wp_mb_off_S),
            "wp_mb_diag_plus_off_dp1_sum_dec12": fmt_dec_S(sum_wp_mb_off_S, S, 12),
            "wp_dp1_diag_plus_off_dp1_sum_S": str(sum_wp_dp1_off_S),
            "wp_dp1_diag_plus_off_dp1_sum_dec12": fmt_dec_S(sum_wp_dp1_off_S, S, 12),
            "sum_diag_excess_mb_ceil_S": str(sum_diag_exc_mb_S),
            "sum_off_excess_dp1_hi_S": str(sum_off_exc_S),
            "delta_wp_mb_off_vs_W24A04_sum_S": str(sum_wp_mb_off_S - sum_w24_S),
            "delta_wp_mb_off_vs_W24A04_sum_dec12": fmt_dec_S(sum_wp_mb_off_S - sum_w24_S, S, 12),
            "delta_wp_mb_off_vs_W24A04_sum_pct": w21.fmt_pct_num(sum_wp_mb_off_S - sum_w24_S, sum_w24_S, 4),
            "increment_wp_mb_off_vs_W26B04_diag_only_sum_S": str(sum_wp_mb_off_S - sum_w26_wp_diag_S),
            "increment_wp_mb_off_vs_W26B04_diag_only_sum_dec12": fmt_dec_S(sum_wp_mb_off_S - sum_w26_wp_diag_S, S, 12),
            "increment_wp_dp1_off_vs_W26B04_diag_only_sum_S": str(sum_wp_dp1_off_S - sum_w26_wp_diag_S),
            "increment_wp_dp1_off_vs_W26B04_diag_only_sum_dec12": fmt_dec_S(sum_wp_dp1_off_S - sum_w26_wp_diag_S, S, 12),
        },
        "script_sha256": sha256_file(script_path),
    }

    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    json_sha = sha256_file(json_path)

    print("=" * 100)
    print(f"AGGREGATE (q = 83, 89, 97) | Total runtime: {total_ms} ms")
    print(f"  W24A-04 Model B sum:          {fmt_dec_S(sum_w24_S, S, 12)} (S={sum_w24_S})")
    print(f"  W26B-04 I_p sum:              {fmt_dec_S(sum_w26_ip_S, S, 12)} (S={sum_w26_ip_S})")
    print(f"  W26B-04 w_p diag-only sum:    {fmt_dec_S(sum_w26_wp_diag_S, S, 12)} (S={sum_w26_wp_diag_S})")
    print(f"  W27A-01 w_p (mb_diag+off):    {fmt_dec_S(sum_wp_mb_off_S, S, 12)} (S={sum_wp_mb_off_S})")
    print(f"    vs W24A-04 sum:             {fmt_dec_S(sum_wp_mb_off_S - sum_w24_S, S, 12)} ({w21.fmt_pct_num(sum_wp_mb_off_S - sum_w24_S, sum_w24_S, 4)})")
    print(f"    inc vs W26B-04 diag-only:   +{fmt_dec_S(sum_wp_mb_off_S - sum_w26_wp_diag_S, S, 12)} (S={sum_wp_mb_off_S - sum_w26_wp_diag_S})")
    print(f"  W27A-01 w_p (dp1_diag+off):   {fmt_dec_S(sum_wp_dp1_off_S, S, 12)} (S={sum_wp_dp1_off_S})")
    print(f"    inc vs W26B-04 diag-only:   {fmt_dec_S(sum_wp_dp1_off_S - sum_w26_wp_diag_S, S, 12)} (S={sum_wp_dp1_off_S - sum_w26_wp_diag_S})")
    print(f"  Saved script SHA-256:         {payload['script_sha256']}")
    print(f"  Saved JSON SHA-256:           {json_sha}")
    print("=" * 100, flush=True)


if __name__ == "__main__":
    main()
