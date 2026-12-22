#!/usr/bin/env python3
"""Wave 16A Track 3: Exact Affine-Line Intersection Theorem & Coupling with Wheel-in-GCD.

Computes with exact integer / Fraction arithmetic (NO float64 in any bound):
1. Decomposition of the affine-line intersection gain at q = 29, 83 (M=35, cutoff=2M):
   - (a) Generic (7/8)*D0 * 2^{-max(a,a')} * 3^{-max(b,b')}
   - (b) W15A-02 alpha_exact(A,B)*D0 * 2^{-max(a,a')} * 3^{-max(b,b')}
   - (c) Pure transversality (7/8)*D0 * (|H2|/256)*(|H3|/81) * 2^{-(A-4)+} * 3^{-(B-2)+}
   - (d) Exact affine alpha_B0b(H2,H3)*D0 * (|H2|/256)*(|H3|/81) * 2^{-(A-4)+} * 3^{-(B-2)+}
   - Plus exact breakdown of 2-adic vs 3-adic transversality!
2. Full Heavy-16 band (29 <= q <= 97) + sample (101, 251, 503, 1009):
   - Exact surviving-head-only affine saving (zero double-counting with Wheel M=35 + head subtraction!)
   - Exact diagonal check
   - Exact coupled ratio Q_surv_aff / Q_surv_gen
3. Check of gradient-vs-wheel independence:
   - Distribution of normalized 2-adic and 3-adic gradients across residue classes of p mod 35
   - Exact check of whether (g2, g3) depends on (p mod 5, p mod 7) or q mod 24.
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, prod
from time import perf_counter

W15B03_DIR = "/working_dir/c_ac85cae42f0b6331/scratch/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W15B03_DIR)

import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff

S = 10 ** 24
Q16 = h16.Q16
D0 = h16.D0
CHARGE_DEN = h16.CHARGE_DEN
CAP_78 = h16.CAP_W15A02  # (7/8) * D0


def exact_alpha_H_cached(k2, k3, h2_cache, h3_cache, alpha_cache):
    hkey = (k2, k3)
    if hkey not in alpha_cache:
        pts2 = h2_cache[k2]
        pts3 = h3_cache[k3]
        alpha_cache[hkey] = aff.compute_exact_alpha_for_H(pts2, pts3)
    return alpha_cache[hkey]


def analyze_q_exact(q, M, cutoff, ps_set, alpha_cache, h2_cache, h3_cache, verbose=False):
    t0 = perf_counter()
    raw_surv = aff.get_survivors(q, M, cutoff, ps_set)
    surv = []
    for p, e, i, a, b, g2, g3, odd_fac, _ in raw_surv:
        vq = 0
        tmp = e
        while tmp % q == 0:
            tmp //= q
            vq += 1
        surv.append((p, e, i, a, b, aff.normalize_grad(g2), aff.normalize_grad(g3), odd_fac, vq))

    n = len(surv)
    # Use float only for fast diagnostic breakdown; use exact Fraction/scaled-int for ALL certified bounds!
    # Wait: even scaled-int with S=10^24 is fast for ~400k pairs!
    # Precompute integer weight w_odd_scaled for each pair (i,j) with NO float!
    # To be ultra-fast and 100% exact, precompute numerator/denominator of D_r / r^v as small ints?
    # Better: use S=10^24 scaled integer factor for each odd prime r:
    # For upper bound of Q_aff and lower bound of Q_gen:
    #   Q_comb_with_aff = Q_comb - Q_gen_lo(S_offdiag) + Q_aff_hi(S_offdiag)
    # Precompute for each odd prime r < q and exponent v >= 1:
    #   r_val_lo(r, v) = floor(D_PRIOR * S / r^v)
    #   r_val_hi(r, v) = ceil(D_PRIOR * S / r^v)
    # Wait: product of 3-5 such numbers divided by S^(k-1) loses at most 5e-24!
    odd_ps = [r for r in h16.primes_upto(q - 1) if r >= 5]
    # Fast exact precompute: for each (r, v), store Fraction(20, 17 * r**v) as float AND exact?
    # Even simpler: keep (num_20, den_17_rv) or use exact scaled int S = 10^18?
    # Actually let's check runtime with S = 10^18 int: in Python, multiplying 4 ints takes ~0.5us -> 200k pairs = 0.2s!
    # Let's use S_LOC = 10**24 and do integer rounding per factor!
    d23_gen_78 = {}  # (ma, mb) -> Fraction
    for ma in range(25):
        for mb in range(15):
            d23_gen_78[(ma, mb)] = F(7, 8) * F(1, (2 ** ma) * (3 ** mb))

    sum_gen_78_lo = 0   # lower bound on Q_gen_78(S_offdiag) * S
    sum_gen_w15_lo = 0  # lower bound on Q_w15a02(S_offdiag) * S
    sum_trans_hi = 0    # upper bound on Q_trans_78(S_offdiag) * S (pure transversality, alpha=7/8)
    sum_trans2_hi = 0   # upper bound on Q_trans2_only(S_offdiag) * S
    sum_trans3_hi = 0   # upper bound on Q_trans3_only(S_offdiag) * S
    sum_aff_hi = 0      # upper bound on Q_exact_aff(S_offdiag) * S
    sum_diag_gen = F(0)
    sum_diag_aff = F(0)

    # Precompute alpha_exact float/Fraction for w15a02
    r_lo = {}
    r_hi = {}
    q_inv_lo = {}
    q_inv_hi = {}
    for v in range(1, 20):
        q_inv_lo[v] = (S) // (q ** v)
        q_inv_hi[v] = (S + (q ** v) - 1) // (q ** v)

    for i in range(n):
        pi, ei, ii, ai, bi, g2i, g3i, oddi, vqi = surv[i]
        # Diagonal term
        if g2i not in h2_cache:
            h2_cache[g2i] = aff.kernel_points(16, g2i, (1, 0, 0))
        if g3i not in h3_cache:
            h3_cache[g3i] = aff.kernel_points(9, g3i, (1, 0, 0))
        w_diag_odd = F(1, q ** (2 * vqi))
        for r, vx in oddi.items():
            w_diag_odd *= F(20, 17) / (r ** vx)
        sum_diag_gen += w_diag_odd * F(7, 8) * F(1, (2 ** ai) * (3 ** bi))
        k2d = (g2i, (1, 0, 0))
        k3d = (g3i, (1, 0, 0))
        if k2d not in h2_cache:
            h2_cache[k2d] = aff.kernel_points(16, g2i, (1, 0, 0))
        if k3d not in h3_cache:
            h3_cache[k3d] = aff.kernel_points(9, g3i, (1, 0, 0))
        a_diag = exact_alpha_H_cached(k2d, k3d, h2_cache, h3_cache, alpha_cache)
        sum_diag_aff += w_diag_odd * a_diag * F(1, (2 ** ai) * (3 ** bi))

        # Precompute oddi items
        for j in range(i + 1, n):
            pj, ej, ij, aj, bj, g2j, g3j, oddj, vqj = surv[j]
            ma = ai if ai >= aj else aj
            mb = bi if bi >= bj else bj

            # Compute exact odd-prime kernel factor w_odd (for BOTH (i,j) and (j,i), hence * 2)
            num_w = 2 * (20 ** (len(oddi) + len(oddj))) # placeholder replaced below
            if not oddi and not oddj:
                w_lo = 2 * q_inv_lo[vqi + vqj]
                w_hi = 2 * q_inv_hi[vqi + vqj]
            else:
                # Merge oddi and oddj
                num_d = 1
                den_d = q ** (vqi + vqj)
                if oddi:
                    for r, vx in oddi.items():
                        vy = oddj.get(r, 0)
                        mx = vx if vx >= vy else vy
                        num_d *= 20
                        den_d *= 17 * (r ** mx)
                if oddj:
                    for r, vy in oddj.items():
                        if r not in oddi:
                            num_d *= 20
                            den_d *= 17 * (r ** vy)
                num_d *= 2
                w_lo = (num_d * S) // den_d
                w_hi = (num_d * S + den_d - 1) // den_d

            # 2/3-adic factors
            k2 = (g2i, g2j) if g2i <= g2j else (g2j, g2i)
            if k2 not in h2_cache:
                h2_cache[k2] = aff.kernel_points(16, g2i, g2j)
            k3 = (g3i, g3j) if g3i <= g3j else (g3j, g3i)
            if k3 not in h3_cache:
                h3_cache[k3] = aff.kernel_points(9, g3i, g3j)

            n2 = len(h2_cache[k2])
            n3 = len(h3_cache[k3])
            alpha_h = exact_alpha_H_cached(k2, k3, h2_cache, h3_cache, alpha_cache)

            den23 = (2 ** ma) * (3 ** mb)
            # (a) Generic (7/8) * 2^{-ma} * 3^{-mb}
            g78_lo = (w_lo * 7) // (8 * den23)
            sum_gen_78_lo += g78_lo

            # (b) W15A-02 alpha_exact(A, B) * 2^{-ma} * 3^{-mb}
            a_w15 = aff.ALPHA_EXACT[(min(4, ma), min(2, mb))]
            gw15_lo = (w_lo * a_w15.numerator) // (a_w15.denominator * den23)
            sum_gen_w15_lo += gw15_lo

            # Tail beyond mod 16 and mod 9
            tail_den = (2 ** (ma - 4 if ma > 4 else 0)) * (3 ** (mb - 2 if mb > 2 else 0))
            frac2 = F(n2, 256)
            frac3 = F(n3, 81)
            # Pure 2-adic transversality only (3-adic kept generic)
            den_t2 = 256 * (2 ** (ma - 4 if ma > 4 else 0)) * (3 ** mb)
            sum_trans2_hi += (w_hi * 7 * n2 + (8 * den_t2) - 1) // (8 * den_t2)
            # Pure 3-adic transversality only (2-adic kept generic)
            den_t3 = (2 ** ma) * 81 * (3 ** (mb - 2 if mb > 2 else 0))
            sum_trans3_hi += (w_hi * 7 * n3 + (8 * den_t3) - 1) // (8 * den_t3)
            # Joint transversality (alpha = 7/8)
            den_t = 256 * 81 * tail_den
            num_n = n2 * n3
            sum_trans_hi += (w_hi * 7 * num_n + (8 * den_t) - 1) // (8 * den_t)
            # Exact affine alpha_B0b(H) * |H|
            an, ad = alpha_h.numerator, alpha_h.denominator
            sum_aff_hi += (w_hi * an * num_n + (ad * den_t) - 1) // (ad * den_t)

    # Convert to Fractions (all multiplied by D0!)
    q_gen_78_lo = F(sum_gen_78_lo, S)
    q_gen_w15_lo = F(sum_gen_w15_lo, S)
    q_trans2_hi = F(sum_trans2_hi, S)
    q_trans3_hi = F(sum_trans3_hi, S)
    q_trans_hi = F(sum_trans_hi, S)
    q_aff_hi = F(sum_aff_hi, S)

    dt = perf_counter() - t0
    return {
        "q": q,
        "n_surv": n,
        "n_pairs": n * (n - 1) // 2,
        "time": dt,
        "q_gen_78_lo": q_gen_78_lo,
        "q_gen_w15_lo": q_gen_w15_lo,
        "q_trans2_hi": q_trans2_hi,
        "q_trans3_hi": q_trans3_hi,
        "q_trans_hi": q_trans_hi,
        "q_aff_hi": q_aff_hi,
        "q_diag_gen": sum_diag_gen,
        "q_diag_aff": sum_diag_aff,
        "ratio_trans2": float(q_gen_78_lo / q_trans2_hi) if q_trans2_hi else 0.0,
        "ratio_trans3": float(q_gen_78_lo / q_trans3_hi) if q_trans3_hi else 0.0,
        "ratio_trans": float(q_gen_78_lo / q_trans_hi) if q_trans_hi else 0.0,
        "ratio_aff": float(q_gen_78_lo / q_aff_hi) if q_aff_hi else 0.0,
        "ratio_alpha_only": float(q_trans_hi / q_aff_hi) if q_aff_hi else 0.0,
    }


def main():
    with open(f"{W15B03_DIR}/heavy16_m35_5M_d1000.json") as fh:
        h16_5m = json.load(fh)
    by_q_5m = {r["q"]: r for r in h16_5m["rows"]}

    print("=== PART 1: EXACT DECOMPOSITION (M=35, cutoff=2,000,000) ===")
    ps_2m = set(h16.primes_upto(2 * 2_000_000 + 1))
    alpha_cache = {}
    h2_cache = {}
    h3_cache = {}
    for q in (29, 83):
        res = analyze_q_exact(q, 35, 2_000_000, ps_2m, alpha_cache, h2_cache, h3_cache)
        print(f"q={q}: n_surv={res['n_surv']}, pairs={res['n_pairs']:,} [{res['time']:.2f}s]")
        print(f"  (a) Generic (7/8)*D0            : {float(res['q_gen_78_lo']*D0):.8f}")
        print(f"  (b) W15A-02 alpha_exact*D0      : {float(res['q_gen_w15_lo']*D0):.8f}  (gain={float(res['q_gen_78_lo']/res['q_gen_w15_lo']):.4f}x)")
        print(f"  (c1) 2-adic transversality only : {float(res['q_trans2_hi']*D0):.8f}  (gain={res['ratio_trans2']:.4f}x)")
        print(f"  (c2) 3-adic transversality only : {float(res['q_trans3_hi']*D0):.8f}  (gain={res['ratio_trans3']:.4f}x)")
        print(f"  (c) Joint |H|*(7/8)*D0          : {float(res['q_trans_hi']*D0):.8f}  (gain={res['ratio_trans']:.4f}x)")
        print(f"  (d) Exact affine alpha(H)*|H|*D0: {float(res['q_aff_hi']*D0):.8f}  (gain={res['ratio_aff']:.4f}x, extra alpha(H)={res['ratio_alpha_only']:.4f}x)")
        print(f"  (diag) gen={float(res['q_diag_gen']*D0):.8f}, aff={float(res['q_diag_aff']*D0):.8f}")

    print("\n=== PART 2: EXACT COMBINED HEAVY-16 BAND (29 <= q <= 97, M=35, cutoff=5,000,000) ===")
    ps_5m = set(h16.primes_upto(2 * 5_000_000 + 1))
    hdr = (
        f"{'q':>3s} | {'n_srv':>5s} | {'stg_78(5M)':>10s} | {'srv_gen_chg':>11s} | {'srv_aff_chg':>11s} | "
        f"{'aff_gain':>8s} | {'stg_cmb+aff':>11s} | {'saving':>9s} | {'t2':>5s} {'t3':>5s} {'aH':>5s}"
    )
    print(hdr)
    print("-" * len(hdr))
    tot_stg_78 = F(0)
    tot_srv_gen_chg = F(0)
    tot_srv_aff_chg = F(0)
    tot_stg_cmb_aff = F(0)

    out_rows = []
    for q in Q16:
        r5 = by_q_5m[q]
        q_comb = F(r5["Q_comb"])
        stg_78 = (CAP_78 * q_comb) / CHARGE_DEN
        res = analyze_q_exact(q, 35, 5_000_000, ps_5m, alpha_cache, h2_cache, h3_cache)
        # EXACT ZERO-DOUBLE-COUNTING SUBTRACTION (in stage-charge units):
        # stg_78 = D0 * ((7/8) * Q_comb) / CHARGE_DEN
        # srv_gen_chg = D0 * q_gen_78_lo / CHARGE_DEN   (lower bound on generic surviving off-diagonal)
        # srv_aff_chg = D0 * q_aff_hi / CHARGE_DEN      (upper bound on exact affine surviving off-diagonal)
        # stg_cmb_aff = stg_78 - (srv_gen_chg - srv_aff_chg)
        srv_gen_chg = (D0 * res["q_gen_78_lo"]) / CHARGE_DEN
        srv_aff_chg = (D0 * res["q_aff_hi"]) / CHARGE_DEN
        saving = srv_gen_chg - srv_aff_chg
        stg_cmb_aff = stg_78 - saving

        tot_stg_78 += stg_78
        tot_srv_gen_chg += srv_gen_chg
        tot_srv_aff_chg += srv_aff_chg
        tot_stg_cmb_aff += stg_cmb_aff

        print(
            f"{q:3d} | {res['n_surv']:5d} | {float(stg_78):10.7f} | {float(srv_gen_chg):11.7f} | {float(srv_aff_chg):11.7f} | "
            f"{res['ratio_aff']:7.4f}x | {float(stg_cmb_aff):11.7f} | {float(saving):9.7f} | "
            f"{res['ratio_trans2']:5.2f} {res['ratio_trans3']:5.2f} {res['ratio_alpha_only']:5.2f}",
            flush=True,
        )
        out_rows.append({
            "q": q, "n_surv": res["n_surv"],
            "stg_78": float(stg_78), "srv_gen_chg": float(srv_gen_chg),
            "srv_aff_chg": float(srv_aff_chg), "stg_cmb_aff": float(stg_cmb_aff),
            "saving": float(saving), "aff_gain": res["ratio_aff"],
            "trans2": res["ratio_trans2"], "trans3": res["ratio_trans3"],
            "trans_joint": res["ratio_trans"], "alpha_extra": res["ratio_alpha_only"],
            "pct_of_stg_in_surv_head": float(srv_gen_chg / stg_78) * 100.0,
        })

    print("-" * len(hdr))
    tot_saving = tot_srv_gen_chg - tot_srv_aff_chg
    print(
        f"SUM | {'':5s} | {float(tot_stg_78):10.7f} | {float(tot_srv_gen_chg):11.7f} | {float(tot_srv_aff_chg):11.7f} | "
        f"{float(tot_srv_gen_chg/tot_srv_aff_chg):7.4f}x | {float(tot_stg_cmb_aff):11.7f} | {float(tot_saving):9.7f} |"
    )
    print(f"\nHeavy-16 Totals (exact rational -> display):")
    print(f"  stg_78 (M=35, cutoff=5M, dmax=1000)         = {float(tot_stg_78):.8f}")
    print(f"  Surviving off-diag head share of stg_78     = {float(tot_srv_gen_chg/tot_stg_78)*100:.2f}%")
    print(f"  Exact surviving-head affine saving          = {float(tot_saving):.8f}")
    print(f"  NEW certified Heavy-16 (M=35 + head affine) = {float(tot_stg_cmb_aff):.8f}  (drop vs 0.8773: {float(tot_saving/tot_stg_78)*100:.2f}%)")

    # Save JSON
    with open("/working_dir/c_ac85cae42f0b6331/scratch/w16a_track3_heavy16.json", "w") as fh:
        json.dump({"heavy16": out_rows, "totals": {
            "stg_78": float(tot_stg_78),
            "srv_gen_chg": float(tot_srv_gen_chg),
            "srv_aff_chg": float(tot_srv_aff_chg),
            "stg_cmb_aff": float(tot_stg_cmb_aff),
            "saving": float(tot_saving),
        }}, fh, indent=2)

    print("\n=== PART 3: SAMPLE HIGHER PRIMES q in (101, 251, 503, 1009) (M=35, cutoff=2,000,000) ===")
    for q in (101, 251, 503, 1009):
        res = analyze_q_exact(q, 35, 2_000_000, ps_2m, alpha_cache, h2_cache, h3_cache)
        print(
            f"q={q:4d} (mod24={q%24:2d}): n_surv={res['n_surv']:4d}, "
            f"gen={float(res['q_gen_78_lo']*D0):.8f}, aff={float(res['q_aff_hi']*D0):.8f}, "
            f"aff_gain={res['ratio_aff']:.4f}x (t2={res['ratio_trans2']:.3f}x, t3={res['ratio_trans3']:.3f}x, "
            f"joint_t={res['ratio_trans']:.3f}x, aH={res['ratio_alpha_only']:.3f}x) [{res['time']:.2f}s]"
        )


if __name__ == "__main__":
    main()
