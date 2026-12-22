#!/usr/bin/env python3
"""Wave 16A Track 3: Gradient Distribution & Wheel-Orthogonality Check."""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd

W15B03_DIR = "/working_dir/c_ac85cae42f0b6331/scratch/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine"
sys.path.insert(0, W15B03_DIR)

import w15b03_heavy16 as h16
import w15b03_affine_intersections as aff


def main():
    cutoff = 2_000_000
    ps_set = set(h16.primes_upto(2 * cutoff + 1))

    # 1. Exact check of theoretical number of primitive directions mod 2^a and 3^b
    #    For prime p=2, exponent a >= 1: |P^1(Z/2^a Z)| = 3 * 2^{a-1}
    #      a=1: 3, a=2: 6, a=3: 12, a=4: 24  (total with a=0: 1+3+6+12+24 = 46)
    #    For prime p=3, exponent b >= 1: |P^1(Z/3^b Z)| = 4 * 3^{b-1}
    #      b=1: 4, b=2: 12  (total with b=0: 1+4+12 = 17)
    # 2. Compute exact expected transversality ratio under UNIFORM primitive gradients
    #    at level (a, a') for prime ell in {2, 3}:
    #    For two independent uniform points u, u' in P^1(Z/ell^k Z) (k = min(a, a')):
    #      Pr(det(u, u') == 0 mod ell^j) for j <= k is exact!
    #      E[ell^{v_ell(det) - k}] = sum_{j=0}^{k-1} Pr(v_ell = j) * ell^{j-k} + Pr(v_ell >= k) * 1.
    print("=== EXACT UNIFORM P^1(Z/ell^k Z) TRANSVERSALITY EXPECTATION ===")
    for ell in (2, 3):
        for k in range(0, 5 if ell == 2 else 3):
            if k == 0:
                print(f"  ell={ell}, k=0: E[|H|/ell^-max] = 1")
                continue
            mod = ell ** k
            dirs = [(1, v) for v in range(mod)] + [(u, 1) for u in range(0, mod, ell)]
            assert len(dirs) == (ell + 1) * (ell ** (k - 1))
            # Count v_ell(u1*v2 - u2*v1) over all pairs (d1, d2)
            cnt = Counter()
            for u1, v1 in dirs:
                for u2, v2 in dirs:
                    det = (u1 * v2 - u2 * v1) % mod
                    if det == 0:
                        j = k
                    else:
                        j = 0
                        tmp = det
                        while tmp % ell == 0:
                            tmp //= ell
                            j += 1
                    cnt[j] += 1
            tot = len(dirs) * len(dirs)
            exp_ratio = sum(F(c, tot) * F(ell ** j, mod) for j, c in cnt.items())
            print(f"  ell={ell}, k={k} (|P^1|={len(dirs):2d}): E[factor] = {exp_ratio} = {float(exp_ratio):.6f}  (inv={float(1/exp_ratio):.4f}x)  dist={dict(sorted(cnt.items()))}")

    # 3. Compute exact C_mod24 ratio under UNIFORM independent primitive gradients!
    #    Uses the exact same exponent buckets as Codex Wave 14 (a in {0,1,2,>=3}, b in {0,>=1})
    #    capped at a0 <= 4, b0 <= 2!
    def mult(a, b):
        return int(a >= 1 and not (a >= 3 and b >= 1)) + int((a >= 2 and b >= 1) or (a == b == 0))

    def e_trans(ell, k):
        if k == 0:
            return F(1)
        # Closed form: for ell^k, Pr(v=j) = (1 - 1/ell)*ell^{-j} for j=0, plus...
        # Verify by direct formula:
        mod = ell ** k
        dirs = [(1, v) for v in range(mod)] + [(u, 1) for u in range(0, mod, ell)]
        tot = len(dirs) * len(dirs)
        s = F(0)
        for u1, v1 in dirs:
            for u2, v2 in dirs:
                det = (u1 * v2 - u2 * v1) % mod
                d = mod if det == 0 else gcd(det, mod)
                s += F(d, mod)
        return s / tot

    # Exact geometric bucket kernel for ell=2 (buckets: 0, 1, 2, 3, >=4) and ell=3 (0, 1, >=2)
    def ker_exact_ell(ell, k_cap):
        # Returns dict (a, a') -> (generic_sum, trans_sum)
        # Weight of exponent x is ell^{-x}
        # Generic pair factor: ell^{-max(x, y)}
        # Transversal expected factor (capped at k_cap): ell^{-max(x, y)} * e_trans(ell, min(k_cap, min(x, y)))
        # Actually exact geometric sum over x in bucket, y in bucket!
        def b_sum_pow(lo, hi_inf):
            if hi_inf:
                return F(ell, (ell ** lo) * (ell - 1))
            return F(1, ell ** lo)

        # Split exact buckets up to k_cap, then >= k_cap
        # Using exact formula for sum_{x,y} ell^{-max(x,y)} with x in B1, y in B2
        from sys import path
        path.insert(0, "/working_dir/c_ac85cae42f0b6331/scratch/w14w15/03_cardinality_free_b0b_bbmst/w15a02_all8_anchors_b0b")
        from trackA_bonf2 import exponent_bucket_kernel
        bks = [(j, j) for j in range(k_cap)] + [(k_cap, None)]
        res = []
        for x in bks:
            row = []
            for y in bks:
                gk = exponent_bucket_kernel(ell, x, y)
                kmin = min(x[0], y[0])
                tk = gk * e_trans(ell, kmin)
                row.append((gk, tk))
            res.append(row)
        return bks, res

    b2, k2 = ker_exact_ell(2, 4)
    b3, k3 = ker_exact_ell(3, 2)
    raw_c = F(0)
    unif_trans_c = F(0)
    unif_trans2_c = F(0)
    unif_trans3_c = F(0)
    for i2, x2 in enumerate(b2):
        for j2, y2 in enumerate(b2):
            g2, t2 = k2[i2][j2]
            for i3, x3 in enumerate(b3):
                for j3, y3 in enumerate(b3):
                    g3, t3 = k3[i3][j3]
                    m = mult(x2[0], x3[0]) * mult(y2[0], y3[0])
                    if m == 0:
                        continue
                    raw_c += m * g2 * g3
                    unif_trans2_c += m * t2 * g3
                    unif_trans3_c += m * g2 * t3
                    unif_trans_c += m * t2 * t3

    print(f"\n=== EXACT MOD-24 CONSTANT UNDER UNIFORM INDEPENDENT GRADIENTS (capped at mod 144) ===")
    print(f"  Generic C_mod24           = {raw_c} = {float(raw_c):.8f}")
    print(f"  Uniform 2-adic trans only = {float(unif_trans2_c):.8f}  (gain = {float(raw_c/unif_trans2_c):.4f}x)")
    print(f"  Uniform 3-adic trans only = {float(unif_trans3_c):.8f}  (gain = {float(raw_c/unif_trans3_c):.4f}x)")
    print(f"  Uniform joint (mod 144)   = {float(unif_trans_c):.8f}  (gain = {float(raw_c/unif_trans_c):.4f}x)")

    # 4. Also compute the FULL (uncapped, L -> infinity) uniform independent gradient constant!
    #    For any prime ell, sum_{a>=0, a'>=0} ... E[|H_ell|] = ell^{-a - a'} (NO max!)
    #    Wait: for fixed (a, a'), the uniform expectation of d/ell^min(a,a') is:
    #      e_trans(ell, k) = (k*(ell-1) + ell) / ((ell+1)*ell^k)  ? Let's verify exact formula!
    print("\n=== CHECKING CLOSED FORM FOR E[d / ell^k] ON P^1(Z/ell^k Z) ===")
    for ell in (2, 3):
        for k in range(1, 5 if ell == 2 else 4):
            val = e_trans(ell, k)
            # Closed form check:
            # Pr(d = ell^j) for j=0: ell/(ell+1)
            # For 1 <= j < k: ell^(1-j)*(ell-1)/((ell+1))? Check directly!
            cf = (F(ell, ell + 1) + sum(F(ell - 1, (ell + 1) * (ell ** j)) * (ell ** j) for j in range(1, k)) + F(1, (ell + 1) * (ell ** (k - 1))) * (ell ** k)) / (ell ** k)
            # Simplify:
            cf2 = F(ell + (k - 1) * (ell - 1) + ell, (ell + 1) * (ell ** k))
            print(f"  ell={ell}, k={k}: exact={val} ({float(val):.6f}), cf={cf} (match={val == cf}), simple_k={float(cf2):.6f}")

    # 5. Check empirical gradient distribution at q=29 vs p mod 35 (wheel independence check)
    surv29 = aff.get_survivors(29, 35, cutoff, ps_set)
    by_mod5_g2 = defaultdict(Counter)
    by_mod7_g2 = defaultdict(Counter)
    for p, e, i, a, b, g2, g3, odd_fac, vq in surv29:
        ng2 = aff.normalize_grad(g2)
        if a >= 1:
            by_mod5_g2[p % 5][aff.normalize_grad((2, ng2[1] % 2, ng2[2] % 2))] += 1
            by_mod7_g2[p % 7][aff.normalize_grad((2, ng2[1] % 2, ng2[2] % 2))] += 1
    print("\n=== q=29 MOD-2 GRADIENT DISTRIBUTION BY p mod 5 (testing Wheel-Gradient independence) ===")
    for r5 in sorted(by_mod5_g2):
        print(f"  p == {r5} mod 5: {dict(sorted(by_mod5_g2[r5].items()))}")
    print("=== q=29 MOD-2 GRADIENT DISTRIBUTION BY p mod 7 ===")
    for r7 in sorted(by_mod7_g2):
        print(f"  p == {r7} mod 7: {dict(sorted(by_mod7_g2[r7].items()))}")


if __name__ == "__main__":
    main()
