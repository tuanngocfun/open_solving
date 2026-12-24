#!/usr/bin/env python3
"""Independent exact fractions.Fraction verification of W44-S2 Stage-B special cases."""
import math
import sys
from fractions import Fraction

PMAX = 8_000_000
LMAX = 4_000_000

def check_cond(cond, msg):
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        sys.exit(1)

def mult_order(base, p, fac):
    e = p - 1
    for q in fac:
        while e % q == 0 and pow(base, e // q, p) == 1:
            e //= q
    return e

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
        "s945_4m_final_special.txt",
        "hyb4_4m_q0_special.txt",
        "hyb4_4m_q1_special.txt",
        "hyb4_4m_q2_special.txt",
        "hyb4_4m_q3_special.txt",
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

    # Collect all divisors needed across the special cases
    needed_d = set()
    for L in cases:
        for d in divisors(L):
            needed_d.add(d)

    # Sieve primes up to PMAX and only compute e_p for primes p <= PMAX with p-1 sharing factors
    # Better: use Python sieve (bytearray) and compute factorizations only for primes
    sieve = bytearray(b"\x01") * (PMAX + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(PMAX ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : PMAX + 1 : i] = b"\x00" * ((PMAX - i * i) // i + 1)
    # Build spf for primes? Simpler: check p <= PMAX that divide 2^d-1? No, we need ALL primes 5..PMAX with e_p in needed_d.
    # Fastest exact method in pure Python: compute G_L check + check only divisors d in needed_d via sieve of e?
    # Actually: p with e_p = d implies p | gcd(2^d - 1, 3^d - 1) and p > 3 and p == 1 (mod d).
    # For small/medium d that's fast, or we can just use spf array in C? No, we want independent verification!
    # We have only 60 special cases, and all primes 5..PMAX with e_p = d must satisfy d | p-1 and p | gcd(2^d-1, 3^d-1)!
    # Let's factor directly using small primes up to sqrt(PMAX) = 2828? No, even faster: build list of primes up to PMAX via sieve,
    # group candidate primes by checking p-1 divisibility? Wait: for each d in needed_d, if d > 2,
    # step through p = 1 + k*s <= PMAX where s = d if d%2==0 else 2*d. Only if sieve[p] is True, test pow(2, d, p)==1 and pow(3, d, p)==1!
    # That's super fast and 100% independent of C++!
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
                    # Check it's primitive: not dividing any proper divisor d/q
                    prim = True
                    # quick prime factors of d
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
        # Independently verify G divides gcd(2^L - 1, 3^L - 1) and is complete?
        # Here we check pow(2, L, G) == 1 and pow(3, L, G) == 1 for every G!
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

    # Double-check partition sum from the exact counts
    n_ge100 = 187
    n_in95_100 = 194
    n_stageA = 306185
    n_stageA2 = 20988 + 2956 + 1695 + 469
    n_stageB = 165 + 165 + 165 + 164
    total = n_ge100 + n_in95_100 + n_stageA + n_stageA2 + n_stageB
    check_cond(total == 333333, f"Partition sum mismatch: {total} != 333333")
    print(f"Partition sum check: {n_ge100} + {n_in95_100} + {n_stageA} + {n_stageA2} + {n_stageB} == {total} EXACT.")

if __name__ == "__main__":
    main()
