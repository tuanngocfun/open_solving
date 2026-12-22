#!/usr/bin/env python3
"""Track C: 100% Rigorous Proved Upper Bound on {2,3}-Smooth Residual Charge under B0b!

Enumerates ALL {2,3}-smooth Pierpont primes p = i_p * 2^a * 3^b + 1 (p > 3, i_p <= 2,
exact order of <2,3> mod p equal to e = 2^a * 3^b, p not in B0b) up to e <= X = 10^12,
and adds the 100% exact rational tail sum for ALL e = 2^a * 3^b > X!
Uses exact Python ints / Fraction (zero float64 in proved bounds).
"""
from fractions import Fraction as F

B0B = {5, 7, 13, 17, 19, 37, 73, 97}
D0_B0B = F(5184, 2257)

# Exact all-8-anchor alpha_exact[(A, B)] from trackA_exact_alpha.py (A=4 covers >=4, B=2 covers >=2)
ALPHA_EXACT = {
    (0, 0): F(2257, 5184),
    (0, 1): F(533, 864),
    (0, 2): F(179, 288),
    (1, 0): F(211, 288),
    (1, 1): F(41, 48),
    (1, 2): F(41, 48),
    (2, 0): F(107, 144),
    (2, 1): F(7, 8),
    (2, 2): F(7, 8),
    (3, 0): F(107, 144),
    (3, 1): F(7, 8),
    (3, 2): F(7, 8),
    (4, 0): F(107, 144),
    (4, 1): F(7, 8),
    (4, 2): F(7, 8),
}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def is_prime_det(n):
    """Deterministic Miller-Rabin for all n < 3.317 * 10^24."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Bases sufficient deterministically for n < 3,317,044,064,679,887,385,961,981
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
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

def is_exact_order_23(p, e, a, b, ip):
    """Verify that the subgroup <2, 3> mod p has EXACT order e = 2^a * 3^b (so index = ip)."""
    require(p - 1 == ip * e, "p-1 mismatch")
    if pow(2, e, p) != 1 or pow(3, e, p) != 1:
        return False
    if a > 0 and pow(2, e // 2, p) == 1 and pow(3, e // 2, p) == 1:
        return False
    if b > 0 and pow(2, e // 3, p) == 1 and pow(3, e // 3, p) == 1:
        return False
    return True

def exact_tail_sum(X):
    """Exact sum of 1/(2^a * 3^b) over ALL a >= 0, b >= 0 with 2^a * 3^b > X."""
    total = F(0)
    b = 0
    p3 = 1
    while p3 <= X:
        # Find smallest a >= 0 with 2^a * p3 > X
        a = 0
        p2 = 1
        while p2 * p3 <= X:
            p2 *= 2
            a += 1
        # sum_{k >= a} 1/(2^k * p3) = 2 / (2^a * p3)
        total += F(2, p2 * p3)
        p3 *= 3
        b += 1
    # For all b' >= b, 3^{b'} > X so ALL a >= 0 qualify:
    # sum_{a >= 0} 1/2^a = 2, sum_{b' >= b} 1/3^{b'} = (3/2) / 3^b -> product = 3 / 3^b
    total += F(3, p3)
    return total

def main():
    X = 10 ** 12
    print(f"=== Track C: Exact {{2,3}}-Smooth Pierpont Prime Residual Charge (e <= {X:,}) ===")

    # First verify ALL e | 144 primes with i_p <= 2
    div144_primes = []
    for a in range(5):
        for b in range(3):
            e = (2 ** a) * (3 ** b)
            for ip in (1, 2):
                p = ip * e + 1
                if p > 3 and is_prime_det(p) and is_exact_order_23(p, e, a, b, ip):
                    div144_primes.append((p, e, ip, a, b))
    div144_set = {x[0] for x in div144_primes}
    require(div144_set == B0B, f"B0b completeness mismatch: {div144_set} vs {B0B}")
    print(f"Verified: B0b = {sorted(B0B)} is 100% COMPLETE for ALL p > 3, i_p <= 2, e | 144!")

    # Now enumerate ALL p = i_p * 2^a * 3^b + 1 with e <= X and p not in B0b
    primes_found = []
    s_raw = F(0)
    s_anchor_alpha = F(0)
    s_codex_alpha = F(0)
    a = 0
    while (2 ** a) <= X:
        p2 = 2 ** a
        b = 0
        while p2 * (3 ** b) <= X:
            e = p2 * (3 ** b)
            for ip in (1, 2):
                p = ip * e + 1
                if p <= 3 or p in B0B:
                    continue
                if is_prime_det(p) and is_exact_order_23(p, e, a, b, ip):
                    primes_found.append((p, e, ip, a, b))
                    s_raw += F(1, e)
                    s_anchor_alpha += ALPHA_EXACT[(min(a, 4), min(b, 2))] * F(1, e)
                    s_codex_alpha += (F(1) if a == 0 else F(15, 16)) * F(1, e)
            b += 1
        a += 1

    primes_found.sort(key=lambda x: (x[1], x[0]))
    print(f"\nFound {len(primes_found)} Pierpont primes (p > 3, i_p <= 2, e <= 10^12, p not in B0b).")
    print("\nFirst 15 primes beyond B0b:")
    print(f"{'p':>10} {'e':>10} {'i_p':>3} {'a':>2} {'b':>2} {'1/e':>12} {'alpha':>10} {'alpha/e':>12}")
    print("-" * 70)
    for p, e, ip, a, b in primes_found[:15]:
        al = ALPHA_EXACT[(min(a, 4), min(b, 2))]
        print(f"{p:>10} {e:>10} {ip:>3} {a:>2} {b:>2} {float(F(1,e)):>12.8f} {str(al):>10} {float(al/e):>12.8f}")

    # Exact tail bound for e = 2^a * 3^b > X:
    # At most 2 primes (i_p = 1, 2) per e!
    # Wait: even better, for ALL e > X, alpha <= 7/8 if a >= 1 (or <= 1 unconditionally).
    # We use the ultra-clean universal factor 2 (for i_p in {1, 2}) * exact_tail_sum(X)!
    tail_e = exact_tail_sum(X)
    tail_primes_ub = 2 * tail_e

    # Total unconditioned sum S_{2,3} = sum 1/e
    total_raw = s_raw + tail_primes_ub
    # Total anchor-aware sum (tail uses alpha <= 1 conservatively)
    total_anchor_alpha = s_anchor_alpha + tail_primes_ub
    total_codex_alpha = s_codex_alpha + tail_primes_ub

    # Multiply by exact D0 = 5184/2257 to get 100% PROVED residual charge upper bound on B0b complement!
    R_raw = D0_B0B * total_raw
    R_codex = D0_B0B * total_codex_alpha
    R_anchor = D0_B0B * total_anchor_alpha

    # Also compute what happens if we remove p=193 (e=96) and/or p=109 (e=108)
    print("\n=== 100% Rigorous Proved Upper Bounds on {2,3}-Smooth Residual Charge (under B0b) ===")
    print(f"Tail sum T(10^12) = sum_{{2^a 3^b > 10^12}} 1/e  = {float(tail_e):.4e}")
    print(f"Tail primes UB (2*T(10^12))                       = {float(tail_primes_ub):.4e}")
    print(f"\n1. Unconditioned sum S_raw = sum 1/e (incl. tail):")
    print(f"   S_raw <= {float(total_raw):.12f}")
    print(f"   D0 * S_raw <= {float(R_raw):.12f}")
    print(f"\n2. Codex {5,17} anchor-aware sum (alpha=15/16 for a>=1, 1 for a=0):")
    print(f"   S_codex <= {float(total_codex_alpha):.12f}")
    print(f"   D0 * S_codex <= {float(R_codex):.12f}")
    print(f"\n3. ALL-8-ANCHOR exact alpha_exact[(A,B)] sum (Track A):")
    print(f"   S_anchor <= {float(total_anchor_alpha):.12f}")
    print(f"   D0 * S_anchor <= {float(R_anchor):.12f}")
    print(f"   (Reduction vs unconditioned D0*S_raw: {(1 - float(R_anchor/R_raw))*100:.2f}%)")
    print(f"   (Reduction vs Codex {5,17}: {(1 - float(R_anchor/R_codex))*100:.2f}%)")

    # Show exact numerator/denominator check for S_raw? (huge integers, print bit length & rounded rational ceiling!)
    def rat_ceil(frac, scale=10**12):
        n = (frac.numerator * scale + frac.denominator - 1) // frac.denominator
        return F(n, scale)

    print(f"\nExact directed 10^-12 rational ceilings:")
    print(f"  S_raw <= {rat_ceil(total_raw)} = {float(rat_ceil(total_raw)):.12f}")
    print(f"  D0*S_raw <= {rat_ceil(R_raw)} = {float(rat_ceil(R_raw)):.12f}")
    print(f"  D0*S_codex <= {rat_ceil(R_codex)} = {float(rat_ceil(R_codex)):.12f}")
    print(f"  D0*S_anchor <= {rat_ceil(R_anchor)} = {float(rat_ceil(R_anchor)):.12f}")

    # Quick check of the contribution of p=193 and p=109 to D0*S_anchor
    for p_check in (193, 109, 163, 433, 257):
        row = next(x for x in primes_found if x[0] == p_check)
        _, e, ip, a, b = row
        al = ALPHA_EXACT[(min(a, 4), min(b, 2))]
        print(f"  p={p_check} (e={e}, a={a}, b={b}): uncond D0/e = {float(D0_B0B/e):.6f}, anchor D0*alpha/e = {float(D0_B0B*al/e):.6f}")

    # Also check: sum over ALL e=2^a*3^b <= 10^12 (even with e|144 NOT excluded) with exact tail at 10^9 vs 10^12
    tail_e9 = exact_tail_sum(10**9)
    print(f"\nCross-check: tail sum at X=10^9: 2*T(10^9) = {float(2*tail_e9):.4e}")
    # Check count of primes with 10^9 < e <= 10^12
    mid_cnt = sum(1 for x in primes_found if x[1] > 10**9)
    mid_mass = sum((F(1, x[1]) for x in primes_found if x[1] > 10**9), F(0))
    print(f"Actual primes in (10^9, 10^12]: count={mid_cnt}, sum 1/e = {float(mid_mass):.4e} <= {float(2*tail_e9):.4e}")

if __name__ == "__main__":
    main()
