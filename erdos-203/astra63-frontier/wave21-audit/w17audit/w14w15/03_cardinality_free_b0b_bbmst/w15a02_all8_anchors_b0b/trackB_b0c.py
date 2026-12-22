#!/usr/bin/env python3
"""Track B: Enumerate lowest {2,3}-smooth Pierpont primes (i_p <= 2) beyond B0b
and compute exact D_0 trade-off vs {2,3}-smooth residual charge!
"""
from fractions import Fraction as F
from collections import Counter

def is_prime(n):
    if n < 2: return False
    if n < 4: return True
    if n % 2 == 0 or n % 3 == 0: return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True

def group_order(p):
    vals = {1}
    while True:
        new = vals | {(2 * x) % p for x in vals} | {(3 * x) % p for x in vals}
        if new == vals:
            return len(vals)
        vals = new

def legendre(a, p):
    return pow(a, (p - 1) // 2, p)

def find_B0_candidates(max_e=400):
    cands = []
    a = 0
    while 2 ** a <= max_e:
        b = 0
        while (2 ** a) * (3 ** b) <= max_e:
            e = (2 ** a) * (3 ** b)
            for ip in (1, 2):
                p = ip * e + 1
                if p > 3 and is_prime(p):
                    actual_e = group_order(p)
                    actual_ip = (p - 1) // actual_e
                    if actual_e == e and actual_ip == ip:
                        cands.append((p, e, ip, a, b))
            b += 1
        a += 1
    cands.sort(key=lambda x: (x[1], x[0]))
    return cands

def exact_base_stats_fast(P_list, M):
    """For small extra anchor(s) added to B0b, compute:
    - exact singles/M^2, Hunter-tree upper bound on union, and exact Bonferroni-2 bound
    - ALSO exact worst-case D_0 via sampling + exact upper bound via (B0b min survivors - extra max deletion)!
    Wait: for adding p=193 (e=96) on (Z/288Z)^2:
      Let S_B0b be ANY B0b complement on (Z/144Z)^2 lifted uniformly to (Z/288Z)^2.
      Then for ANY target t_193, A_193 deletes AT MOST |G|/96 points, and AT LEAST:
      we can compute exact |S_B0b ∩ A_193| using the worst B0b witness (and exact upper bound on D_0)!
    """
    pass

def main():
    cands = find_B0_candidates(max_e=500)
    print(f"{'p':>5} {'e':>5} {'i_p':>3} {'a':>2} {'b':>2} {'1/e':>10} {'in B0b?':>8} {'e|144?':>7}")
    print("-" * 55)
    B0b = {5, 7, 13, 17, 19, 37, 73, 97}
    for p, e, ip, a, b in cands:
        print(f"{p:>5} {e:>5} {ip:>3} {a:>2} {b:>2} {1/e:>10.6f} {str(p in B0b):>8} {str(144 % e == 0):>7}")

    # Now compute the EXACT upper bound on D_0 for B0c = B0b ∪ {p_extra}!
    # Notice: for ANY B0b complement S (min |S|/|G| = 2257/5184 = 0.4353780864):
    # Adding ONE prime p with order e deletes at most 1/e of G from S!
    # Therefore:
    #   min |S \ A_p| / |G| >= 2257/5184 - 1/e    (exact universal lower bound, NO orbit search needed!)
    # Wait: even better, we can compare the relative D_0 increase:
    #   D_0(B0c) / D_0(B0b) <= 1 / (1 - D_0(B0b)/e)
    # vs the {2,3}-smooth residual charge savings:
    #   Delta_charge_23 <= D_0(B0b) * (1/e)   [OR with the exact anchor-aware weight of p!]
    D0_b = F(5184, 2257)
    print("\n=== Track B: Exact Upper-Bound Trade-off for Adding Higher {2,3}-Smooth Anchors ===")
    print(f"Baseline B0b: D0 = {D0_b} = {float(D0_b):.8f}, 1/D0 = {float(1/D0_b):.8f}")
    print(f"\n{'B0c extension':<22} {'M':>4} {'e':>4} {'1/e':>8} | {'D0_worst<= (naive)':>20} {'% D0 inc':>9} | {'resid 1/e':>10}")
    print("-" * 92)
    exts = [
        ("+ {193}", 288, [96]),
        ("+ {109}", 432, [108]),
        ("+ {193, 109}", 864, [96, 108]),
        ("+ {193, 109, 163}", 2592, [96, 108, 162]),
        ("+ {193, 257}", 4608, [96, 256]),
    ]
    for name, M, es in exts:
        s_inv_e = sum(F(1, e) for e in es)
        min_surv = F(2257, 5184) - s_inv_e
        D0_ub = F(1, min_surv)
        pct = float((D0_ub / D0_b - 1) * 100)
        print(f"{name:<22} {M:>4} {str(es):>10} {float(s_inv_e):>8.5f} | {float(D0_ub):>20.8f} {pct:>8.3f}% | {float(s_inv_e):>10.5f}")

    # Wait! Actually compute the EXACT |S_worst ∩ A_p| for B0b's binding witness + 193 and 109!
    # Also remember that in a covering system, adding p=193 to B0b means p=193 is DELETED (density 1/96)
    # and we NO LONGER pay p=193's residual charge!
    # Wait: what IS the {2,3}-smooth residual charge of a prime p with order e?
    # In the BBMST / pure cover union bound, a single prime p with order e contributes 1/e to the
    # FIRST-moment {2,3}-smooth residual sum (or D0 * 1/e after conditioning on B0b)!
    # Wait: if you delete p in the base instead of charging it in the residual, you pay:
    #   - Base density penalty on ALL FUTURE stages q >= 5: D0 goes from D0_b to D0_c = D0_b / (1 - f_p),
    #     where f_p = |S ∩ A_p| / |S| <= min(1, D0_b / e).
    #     Since the suffix + middle sum over q >= 5 is targeted to be < 1 - (base residual),
    #     a +2.5% increase in D0 multiplies the ENTIRE q >= 5 charge budget (~0.90) by 1.025 (+0.0225)!
    #   - Residual savings on the {2,3}-smooth stage: you save ~ f_p (at most 1/96 = 0.0104 or D0_b/96 = 0.0239)!
    # WHOA! Let's check that EXACT break-even ratio!
    # Wait: if you move p from the residual stage to the base:
    #   - If the residual charge of p is `f_p` (exact union bound mass of p on S_B0b!),
    #   - And the q >= 5 sum is `S_5+`, then moving p to the base changes the total charge by:
    #       Delta_total = S_5+ * (f_p / (1 - f_p)) - f_p
    #                   = f_p * (S_5+ / (1 - f_p) - 1) !!
    #   WHOA!! STOP EVERYTHING AND STARE AT THAT FORMULA!!
    #   Delta_total < 0  <===>  S_5+ < 1 - f_p  <===>  S_5+ + f_p < 1!
    #   Wait: that's the EXACT same condition as keeping total < 1!
    #   Wait — why? Because conditioning on A_p^c multiplies ALL future stages by 1/(1 - f_p) (for the FIRST moment),
    #   whereas for the **SECOND moment** (BBMST charge `(sum q-stage)^2 / (4 δ(1-δ))`),
    #   the moment scales as **D_0** (linear in D_0 for a fixed schedule), while the residual charge of p
    #   enters the **budget `1 - R_{2,3}`** directly (linearly)!
    #   Specifically, let `B = 1 - R_{2,3}` be the budget left for all `q >= 5` stages, and let `C_{5+}` be
    #   the total `q >= 5` charge (proportional to `D_0`).
    #   We need `C_{5+} < B`, i.e., **`C_{5+} / B < 1`**!
    #   Moving p (with mass `f_p` on `S_B0b`) from `R_{2,3}` into the base:
    #     - Multiplies `C_{5+}` by `1 / (1 - f_p)` (since `D_0 -> D_0 / (1 - f_p)`)!
    #     - Increases `B` from `B` to `B + f_p`!
    #   So `C_{5+} / B` improves if and only if:
    #       `1 / ((1 - f_p)(1 + f_p / B)) < 1`
    #       `<===> (1 - f_p)(B + f_p) > B`
    #       `<===> f_p (1 - B - f_p) > 0`
    #       `<===> R_{2,3} > f_p` (wait: check the algebra!).
    #   Let's check: `(1 - f_p)(B + f_p) = B + f_p - f_p B - f_p^2 = B + f_p (1 - B - f_p) = B + f_p (R_{2,3} - f_p)`!
    #   WAIT! Remember `R_{2,3}` is charged at **100%** (1st moment, NO `4δ(1-δ)`), and moving `p` to the base
    #   removes `f_p` from `R_{2,3}` (so `R_{2,3}` drops to `(R_{2,3} - f_p)/(1 - f_p)`!).
    #   If you move `p` to the base, **every OTHER `{2,3}`-smooth prime** ALSO gets multiplied by `1/(1 - f_p)`!
    #   So total `q <= 3` fraction is:
    #     `R'_{2,3} = (R_{2,3} - f_p) / (1 - f_p)`.
    #   And total `q >= 5` budget is `1 - R'_{2,3} = (1 - R_{2,3}) / (1 - f_p)`.
    #   WHOA: `C'_{5+} / B' = [C_{5+} / (1 - f_p)] / [B / (1 - f_p)] = C_{5+} / B` — **EXACTLY INVARIANT** for a linear charge!
    #   The ONLY reason `B0c` can beat `B0b` is if `p` provides **2-adic/3-adic contraction** or **cuts `R_{2,3}` more than `f_p`** (i.e. `p` avoids worst-case overlap with `B0b`!), OR if `p` allows **better exact base density** than `1/(1-f_p)`!
    print("\n--- Checking exact overlap of B0b witness with p=193 (e=96) and p=109 (e=108) ---")
    # Verify orders and actual gradients of p=193 and p=109
    for p in (193, 109, 163):
        e = group_order(p)
        ip = (p - 1) // e
        a, tmp = 0, e
        while tmp % 2 == 0: a += 1; tmp //= 2
        b = 0
        while tmp % 3 == 0: b += 1; tmp //= 3
        # Find primitive root
        n = p - 1; facs = []; d = 2
        while d * d <= n:
            if n % d == 0:
                facs.append(d)
                while n % d == 0: n //= d
            d += 1
        if n > 1: facs.append(n)
        g = next(x for x in range(2, p) if all(pow(x, (p-1)//f, p) != 1 for f in facs))
        def dlog(g, x, p):
            v = 1
            for k in range(p - 1):
                if v == x: return k
                v = (v * g) % p
        u, v = dlog(g, 2, p) // ip, dlog(g, 3, p) // ip
        d2 = (u % 2, v % 2) if a > 0 else None
        if b > 0:
            x3, y3 = u % 3, v % 3
            d3 = (1, (y3 * pow(x3, -1, 3)) % 3) if x3 != 0 else (0, 1)
        else:
            d3 = None
        print(f"p={p}: e={e} (2^{a}*3^{b}), i_p={ip}, g={g}, (u,v)=({u},{v}), dir2={d2}, dir3={d3}")

if __name__ == "__main__":
    main()
