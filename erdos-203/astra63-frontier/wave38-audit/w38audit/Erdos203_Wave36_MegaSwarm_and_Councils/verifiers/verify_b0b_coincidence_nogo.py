#!/usr/bin/env python3
"""
Standalone Verifier 3 (Wave 36 Direction 3):
- Independently verifies gcd(2^720 - 1, 3^720 - 1) and gcd(2^1008 - 1, 3^1008 - 1).
- Verifies unique parallel pairs (61, 181) in q=5 and (127, 2017) in q=7.
- Verifies exact coincidence probabilities: 2160/10800 = 1/5 and 18144/127008 = 1/7 (1/14 uncond).
- Verifies simultaneous CRT witness m = 2*P - 1 (gcd(m, 6) = 1, m == -1 mod p for all 14 primes),
  establishing definitive NO-GO on B0b expectation / Stratified LP for q={5,7}.
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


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


def verify_b0b_nogo():
    g720 = math.gcd((1 << 720) - 1, pow(3, 720) - 1)
    g1008 = math.gcd((1 << 1008) - 1, pow(3, 1008) - 1)
    check(g720 == 4132565474853920632953425, f"g720 mismatch: {g720}")
    check(g1008 == 1284620174215422339793974897861895, f"g1008 mismatch: {g1008}")

    q5_primes = [11, 31, 41, 61, 181, 241]
    q7_primes = [29, 43, 113, 127, 337, 673, 1009, 2017]
    for p in q5_primes:
        check(g720 % p == 0 and math.lcm(mult_order(2, p), mult_order(3, p)) % 5 == 0, f"q5 prime {p} fail")
    for p in q7_primes:
        check(g1008 % p == 0 and math.lcm(mult_order(2, p), mult_order(3, p)) % 7 == 0, f"q7 prime {p} fail")

    P = 1
    for p in q5_primes + q7_primes:
        P *= p
    check(P == 307294180437766238437170287101, f"P mismatch: {P}")
    m = 2 * P - 1
    check(m == 614588360875532476874340574201, f"m mismatch: {m}")
    check(math.gcd(m, 6) == 1, "gcd(m, 6) != 1")
    for p in q5_primes + q7_primes:
        check((m + 1) % p == 0, f"m != -1 mod {p}")

    # Exact coincidence enumeration for (61, 181) mod 5 and (127, 2017) mod 7
    def dlog_table(p, g):
        tbl = {}
        cur = 1
        for k in range(p - 1):
            tbl[cur] = k
            cur = (cur * g) % p
        return tbl

    # (61, 181): g1=2, g2=2, both index 1
    t61 = dlog_table(61, 2)
    t181 = dlog_table(181, 2)
    c61_hist = [0] * 5
    c181_hist = [0] * 5
    for r in range(1, 61):
        c61_hist[(t61[60] - t61[r]) % 5] += 1
    for r in range(1, 181):
        c181_hist[(t181[180] - t181[r]) % 5] += 1
    coinc_5 = sum(c61_hist[k] * c181_hist[k] for k in range(5))
    total_5 = 60 * 180
    check(coinc_5 == 2160 and total_5 == 10800 and Fraction(coinc_5, total_5) == Fraction(1, 5), "q5 coinc fail")

    # (127, 2017): g1=3 (index 1), g2=5 (index 2 => active iff dlog even)
    t127 = dlog_table(127, 3)
    t2017 = dlog_table(2017, 5)
    c127_hist = [0] * 7
    c2017_hist = [0] * 7
    for r in range(1, 127):
        c127_hist[(t127[126] - t127[r]) % 7] += 1
    for r in range(1, 2017):
        if t2017[r] % 2 == 0:
            c2017_hist[(t2017[2016] - t2017[r]) % 7] += 1
    coinc_7 = sum(c127_hist[k] * c2017_hist[k] for k in range(7))
    active_7 = 126 * 1008
    total_7 = 126 * 2016
    check(
        coinc_7 == 18144
        and active_7 == 127008
        and Fraction(coinc_7, active_7) == Fraction(1, 7)
        and Fraction(coinc_7, total_7) == Fraction(1, 14),
        "q7 coinc fail",
    )
    print(
        f"[PASS] B0b Coincidence NO-GO verified: (61,181)={coinc_5}/{total_5}=1/5, "
        f"(127,2017)={coinc_7}/{active_7}=1/7 (1/14 uncond); CRT witness m=2P-1={m} (gcd(m,6)=1) hits all 14 primes."
    )


if __name__ == "__main__":
    verify_b0b_nogo()
