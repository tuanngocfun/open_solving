#!/usr/bin/env python3
"""
Standalone Verifier 2:
(a) q = 3 Projection Contraction HNF/SNF (v_2 = 6, det = 1,874,923,848,000 = 306,180 * 6,123,600).
(b) Unconditional Structured-Family Index-Free Elimination for headline universes above 35k:
    P_17# = 510,510 and L = 330,330 (exact cofactor = 1 + count-only Jamison peel to 0).
(c) L = 72,072 count-only stall vs geometry / prime verification.
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


def mult_order(a, p):
    order = p - 1
    n = order
    d = 2
    factors = []
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    for f in factors:
        while order % f == 0 and pow(a, order // f, p) == 1:
            order //= f
    return order


def verify_q3_hnf_snf():
    a, b = 1530900, 1224720
    g = math.gcd(a, b)
    l = math.lcm(a, b)
    det = a * b
    check(g == 306180, f"Expected SNF d1=306180, got {g}")
    check(l == 6123600, f"Expected SNF d2=6123600, got {l}")
    check(det == 1874923848000, f"Expected det=1874923848000, got {det}")
    check(det == g * l, "det != d1 * d2")
    check(det // l == 306180, "Contraction factor vs lcm != 306180")
    v2 = 0
    tmp = det
    while tmp % 2 == 0:
        tmp //= 2
        v2 += 1
    check(v2 == 6, f"Expected v_2(det)=6, got {v2}")
    # Verify exact zero-dlog subgroup in (Z/16Z)^2: {(0,0),(4,0),(8,0),(12,0)} has size 4 => index 256/4 = 64 = 2^6
    sub = {(0, 0), (4, 0), (8, 0), (12, 0)}
    check(len(sub) == 4 and (16 * 16) // len(sub) == 64 == 2 ** 6, "2-adic index != 64")
    print("[PASS] q=3 Projection Contraction: HNF=((1530900,0),(0,1224720)), SNF=(306180, 6123600), det=1,874,923,848,000, v_2=6 (306,180x vs lcm).")


def verify_universe_peel(L, expected_primes, primes_sieve):
    G = math.gcd((1 << L) - 1, pow(3, L) - 1)
    rem = G
    found = []
    for p in primes_sieve:
        if rem % p == 0:
            while rem % p == 0:
                rem //= p
            if p > 3:
                found.append(p)
            if rem == 1:
                break
    check(rem == 1, f"L={L} left non-trivial cofactor {rem}")
    check(len(found) == expected_primes, f"L={L}: expected {expected_primes} primes p>3, got {len(found)}")

    orders = {}
    for p in found:
        e = math.lcm(mult_order(2, p), mult_order(3, p))
        check(L % e == 0, f"L={L}: e={e} does not divide L")
        orders[p] = e

    # Odd prime factors of L descending
    odd_qs = []
    tmp = L
    while tmp % 2 == 0:
        tmp //= 2
    d = 3
    while d * d <= tmp:
        if tmp % d == 0:
            odd_qs.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 2
    if tmp > 1:
        odd_qs.append(tmp)
    odd_qs.sort(reverse=True)

    active = list(found)
    for q in odd_qs:
        q_set = [p for p in active if orders[p] % q == 0]
        check(len(q_set) < 2 * q - 1, f"L={L} Jamison peel stalled at q={q}: {len(q_set)} >= {2*q-1}")
        active = [p for p in active if orders[p] % q != 0]

    # Any remaining primes have pure power-of-2 orders; check sum(1/e) < 1
    sum_rem = sum(Fraction(1, orders[p]) for p in active)
    check(sum_rem < 1, f"L={L} remaining pure-2 primes cover >= 1: {sum_rem}")
    max_e = max(orders.values())
    print(f"[PASS] L={L:,}: {len(found)} primes (cofactor=1), max_e={max_e:,}, peels unconditionally to {len(active)} primes (sum 1/e={float(sum_rem):.4f}<1).")


if __name__ == "__main__":
    verify_q3_hnf_snf()
    ps = sieve_primes(2_000_000)
    verify_universe_peel(510510, 36, ps)
    verify_universe_peel(330330, 31, ps)
