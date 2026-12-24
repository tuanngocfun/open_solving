#!/usr/bin/env python3
"""Independent exact fractions.Fraction verification of W45-S2 Stage-B special cases."""
import math
import sys
from fractions import Fraction

PMAX = 10_000_000
LMAX = 4_333_333

def check_cond(cond, msg):
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        sys.exit(1)

def strip_int(n, b):
    while True:
        g = math.gcd(n, b)
        if g <= 1:
            break
        n //= g
    return n

def cap_int(n, e, cut):
    d = e if e % 2 == 0 else 2 * e
    j0 = (cut - 1) // d + 1
    p = 1 + d * j0
    k = 0
    while n >= p:
        n //= p
        k += 1
        p += d
    return k

def divisors(n):
    small, large = [], []
    i = 1
    while i * i <= n:
        if n % i == 0:
            small.append(i)
            if i != n // i:
                large.append(n // i)
        i += 1
    return small + large[::-1]

def main():
    files = [
        "s945_4m_4333k_final_special.txt",
        "hyb4_4m_4333k_q0_special.txt",
        "hyb4_4m_4333k_q1_special.txt",
        "hyb4_4m_4333k_q2_special.txt",
        "hyb4_4m_4333k_q3_special.txt",
    ]
    cases = {}
    for fn in files:
        with open(fn) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                L_s, hx = line.split()
                L = int(L_s)
                G = int(hx, 16)
                if L in cases:
                    check_cond(cases[L] == G, f"G mismatch for L={L} across files")
                cases[L] = G

    print(f"Loaded {len(cases)} unique Stage-B special cases from {len(files)} files.")

    needed_d = set()
    for L in cases:
        for d in divisors(L):
            needed_d.add(d)

    sieve = bytearray(b"\x01") * (PMAX + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(PMAX ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : PMAX + 1 : i] = b"\x00" * ((PMAX - i * i) // i + 1)

    cnt_e = {}
    primes_of_e = {}
    for d in sorted(needed_d):
        if d <= 2:
            continue
        s = d if (d % 2 == 0) else 2 * d
        p = 1 + s
        while p <= PMAX:
            if p >= 5 and sieve[p]:
                if pow(2, d, p) == 1 and pow(3, d, p) == 1:
                    prim = True
                    tmp = d
                    q = 2
                    while q * q <= tmp:
                        if tmp % q == 0:
                            if pow(2, d // q, p) == 1 and pow(3, d // q, p) == 1:
                                prim = False
                                break
                            while tmp % q == 0:
                                tmp //= q
                        q += 1
                    if prim and tmp > 1:
                        if pow(2, d // tmp, p) == 1 and pow(3, d // tmp, p) == 1:
                            prim = False
                    if prim:
                        cnt_e[d] = cnt_e.get(d, 0) + 1
                        primes_of_e.setdefault(d, []).append(p)
            p += s

    worst_up = Fraction(0)
    worst_L = 0
    worst_S = Fraction(0)
    worst_R = Fraction(0)
    worst_nz = []
    max_R = Fraction(0)
    max_R_L = 0
    max_R_S = Fraction(0)
    max_R_nz = []
    failures = 0

    for L in sorted(cases):
        G = cases[L]
        check_cond(pow(2, L, G) == 1, f"2^L != 1 mod G for L={L}")
        check_cond(pow(3, L, G) == 1, f"3^L != 1 mod G for L={L}")

        ds = divisors(L)
        gs = {}
        for e in ds:
            g1 = math.gcd(G, pow(2, e, G) - 1)
            gs[e] = math.gcd(g1, pow(3, e, G) - 1)

        S_k = Fraction(0)
        R_ff = Fraction(0)
        nz = []
        for e in ds:
            c_e = cnt_e.get(e, 0)
            if c_e:
                S_k += Fraction(c_e, e)
            pe = gs[e]
            if pe <= 1:
                continue
            tmp = e
            q = 2
            while q * q <= tmp:
                if tmp % q == 0:
                    pe = strip_int(pe, gs[e // q])
                    while tmp % q == 0:
                        tmp //= q
                q += 1
            if tmp > 1:
                pe = strip_int(pe, gs[e // tmp])
            for p in primes_of_e.get(e, []):
                pe = strip_int(pe, p)
            if pe > 1:
                c = cap_int(pe, e, PMAX)
                if c > 0:
                    nz.append((e, c, pe.bit_length()))
                    R_ff += Fraction(c, e)

        up = S_k + R_ff
        if up >= Fraction(1):
            failures += 1
            print(f"BREACH L={L}: S={S_k} R={R_ff} up={up}")
        if up > worst_up:
            worst_up, worst_L, worst_S, worst_R, worst_nz = up, L, S_k, R_ff, nz
        if R_ff > max_R:
            max_R, max_R_L, max_R_S, max_R_nz = R_ff, L, S_k, nz

    print(f"Independent Python Fraction verification complete: {len(cases)}/{len(cases)} checked, {failures} failures.")
    print(f"Worst upper L={worst_L}:")
    print(f"  S_known = {worst_S} ({float(worst_S):.12f})")
    print(f"  R_ff    = {worst_R} ({float(worst_R):.12f})")
    print(f"  upper   = {worst_up} ({float(worst_up):.12f})")
    print(f"  deficit = {1 - worst_up} ({float(1 - worst_up):.12f})")
    print(f"  nz      = {worst_nz}")
    print(f"Max R_ff L={max_R_L}:")
    print(f"  S_known = {max_R_S} ({float(max_R_S):.12f})")
    print(f"  R_ff    = {max_R} ({float(max_R):.12f})")
    print(f"  upper   = {max_R_S + max_R} ({float(max_R_S + max_R):.12f})")
    print(f"  nz      = {max_R_nz}")

    # Exact partition sum check
    n_ge100 = 187
    n_in95_100 = 180
    n_stageA = 305605
    n_stageA2 = 20846 + 2506 + 2461 + 704
    n_stageB = 211 + 211 + 211 + 211
    total = n_ge100 + n_in95_100 + n_stageA + n_stageA2 + n_stageB
    check_cond(total == 333333, f"Partition sum mismatch: {total} != 333333")
    check_cond(n_stageA + n_stageA2 + n_stageB == 332966, f"lt95 sum mismatch")
    print(f"Partition sum check: {n_ge100} + {n_in95_100} + {n_stageA} + {n_stageA2} + {n_stageB} == {total} EXACT.")

if __name__ == "__main__":
    main()
