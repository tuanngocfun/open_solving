#!/usr/bin/env python3
"""
Standalone Verifier 1:
(a) AG(2, 13) 25-line cover witness (169/169 points, [X^12 Y^12] == 0 mod 13, reduced == 0).
(b) Exact (11, 13) 2-Prime Coupled-Fibre Jamison Proof eliminating L = 120,120.
Zero bare asserts; python3 -B -O safe.
"""
import math
from fractions import Fraction


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def mult_order(a, p):
    if math.gcd(a, p) != 1:
        raise RuntimeError(f"gcd({a}, {p}) != 1")
    order = p - 1
    d = 2
    n = order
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


def vp(n, p):
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def primitive_root(p):
    phi = p - 1
    n = phi
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    for g in range(2, p):
        if all(pow(g, phi // f, p) != 1 for f in factors):
            return g
    raise RuntimeError(f"No primitive root for {p}")


def dlog_mod_q(val, g, p, q):
    """Return dlog_g(val) mod q using q-th power character in F_p^*."""
    exp = (p - 1) // q
    target = pow(val, exp, p)
    step = pow(g, exp, p)
    cur = 1
    for r in range(q):
        if cur == target:
            return r
        cur = (cur * step) % p
    raise RuntimeError(f"dlog_mod_q failed for val={val}, p={p}, q={q}")


def projective_dir(p, q):
    g = primitive_root(p)
    a = dlog_mod_q(2, g, p, q)
    b = dlog_mod_q(3, g, p, q)
    if a == 0 and b == 0:
        return None
    if a != 0:
        inv_a = pow(a, q - 2, q)
        return (1, (b * inv_a) % q)
    return (0, 1)


def verify_ag2_13_witness():
    q = 13
    witness = {
        (0, 1): [0, 12],
        (1, 0): [0],
        (1, 2): [2],
        (1, 3): [1, 8],
        (1, 4): [0],
        (1, 5): [6, 9, 12],
        (1, 6): [0, 11],
        (1, 7): [0, 3, 10],
        (1, 8): [9],
        (1, 9): [8],
        (1, 10): [7, 9, 12],
        (1, 11): [6, 9, 12],
        (1, 12): [2, 5],
    }
    lines = [(a, b, c) for (a, b), cs in witness.items() for c in cs]
    check(len(lines) == 25, f"Expected 25 lines, got {len(lines)}")
    check(len(witness) == 13, f"Expected 13 directions, got {len(witness)}")
    max_mult = max(len(cs) for cs in witness.values())
    check(max_mult == 3, f"Expected max_mult=3, got {max_mult}")
    all_dirs = {(0, 1)} | {(1, b) for b in range(q)}
    missing = sorted(all_dirs - set(witness.keys()))
    check(missing == [(1, 1)], f"Expected missing [(1, 1)], got {missing}")

    covered = 0
    for x in range(q):
        for y in range(q):
            if any((a * x + b * y - c) % q == 0 for (a, b, c) in lines):
                covered += 1
    check(covered == 169, f"Expected 169/169 covered, got {covered}")

    # Exact polynomial product mod 13 (raw and reduced mod X^13 - X, Y^13 - Y)
    poly = {(0, 0): 1}
    for (a, b, c) in lines:
        nxt = {}
        terms = []
        if a % q:
            terms.append((1, 0, a % q))
        if b % q:
            terms.append((0, 1, b % q))
        if (-c) % q:
            terms.append((0, 0, (-c) % q))
        for (i, j), coeff in poly.items():
            for (di, dj, tc) in terms:
                k = (i + di, j + dj)
                nxt[k] = (nxt.get(k, 0) + coeff * tc) % q
        poly = {k: v for k, v in nxt.items() if v != 0}

    coeff_12_12 = poly.get((12, 12), 0)
    check(coeff_12_12 == 0, f"Expected [X^12 Y^12]=0 mod 13, got {coeff_12_12}")

    # Reduce mod (X^13 - X, Y^13 - Y)
    red = {}
    for (i, j), v in poly.items():
        ri = i
        while ri >= q:
            ri = ri - q + 1
        rj = j
        while rj >= q:
            rj = rj - q + 1
        red[(ri, rj)] = (red.get((ri, rj), 0) + v) % q
    red = {k: v for k, v in red.items() if v != 0}
    check(len(red) == 0, f"Reduced polynomial nonzero: {len(red)} terms")
    print("[PASS] AG(2, 13) 25-line cover witness: 169/169 covered, max_mult=3, missing=(1,1), [X^12 Y^12]=0, reduced=0.")


def factor_small_limit(n, limit=1_000_000):
    primes = []
    # Simple sieve up to limit
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    rem = n
    found = {}
    for p in range(2, limit + 1):
        if sieve[p] and rem % p == 0:
            exp = 0
            while rem % p == 0:
                rem //= p
                exp += 1
            found[p] = exp
            if rem == 1:
                break
    return found, rem


def verify_L120120_proof():
    L = 120120
    G = math.gcd((1 << L) - 1, pow(3, L) - 1)
    factors, cofactor = factor_small_limit(G, 1_000_000)
    check(cofactor == 1, f"Non-trivial cofactor {cofactor} for L={L}")
    primes = sorted(p for p in factors if p > 3)
    check(len(primes) == 55, f"Expected 55 primes p>3, got {len(primes)}")

    c00, c10, c01, c11 = [], [], [], []
    anomalies = []
    orders = {}
    for p in primes:
        o2 = mult_order(2, p)
        o3 = mult_order(3, p)
        e = math.lcm(o2, o3)
        check(L % e == 0, f"Order {e} does not divide {L}")
        orders[p] = (o2, o3, e)
        d11 = (e % 11 == 0)
        d13 = (e % 13 == 0)
        if d11 and (vp(e, 11) != 1 or vp(p - 1, 11) != 1):
            anomalies.append((p, 11, vp(e, 11), vp(p - 1, 11)))
        if d13 and (vp(e, 13) != 1 or vp(p - 1, 13) != 1):
            anomalies.append((p, 13, vp(e, 13), vp(p - 1, 13)))
        if not d11 and not d13:
            c00.append(p)
        elif d11 and not d13:
            c10.append(p)
        elif not d11 and d13:
            c01.append(p)
        else:
            c11.append(p)

    check(len(anomalies) == 0, f"Unexpected anomalies: {anomalies}")
    check(
        (len(c00), len(c10), len(c01), len(c11)) == (15, 15, 14, 11),
        f"Expected (15, 15, 14, 11), got {(len(c00), len(c10), len(c01), len(c11))}",
    )

    dirs_c11_in_11 = set()
    dirs_c11_in_13 = set()
    for p in c11:
        d11 = projective_dir(p, 11)
        d13 = projective_dir(p, 13)
        check(d11 is not None, f"p={p} degenerate in AG(2,11)")
        check(d13 is not None, f"p={p} degenerate in AG(2,13)")
        dirs_c11_in_11.add(d11)
        dirs_c11_in_13.add(d13)

    check(len(dirs_c11_in_11) == 7, f"Expected D(c11) in AG(2,11) = 7, got {len(dirs_c11_in_11)}")
    check(len(dirs_c11_in_13) == 9, f"Expected D(c11) in AG(2,13) = 9, got {len(dirs_c11_in_13)}")

    # Jamison coupled-fibre inequalities
    check(len(c01) + len(c11) == 25 == 2 * 13 - 1, "14 + 11 == 25 == 2*13 - 1 failed")
    check(len(dirs_c11_in_11) >= 2, "Need D(c11) >= 2 in AG(2,11) to force |U| <= 1")
    check(len(c10) + 1 == 16 < 21 == 2 * 11 - 1, "15 + 1 = 16 < 21 = 2*11 - 1 failed")

    # Subperiod L/143 = 840 check
    sum_inv = sum(Fraction(1, orders[p][2]) for p in c00)
    check(sum_inv < 1, f"Expected sum(1/e_p) < 1 on c00, got {float(sum_inv)}")
    # Count-only Jamison peel on c00
    rem = list(c00)
    for q in [7, 5, 3]:
        q_primes = [p for p in rem if orders[p][2] % q == 0]
        check(len(q_primes) < 2 * q - 1, f"Peel failed at q={q}: {len(q_primes)} >= {2*q-1}")
        rem = [p for p in rem if orders[p][2] % q != 0]
    check(rem == [5], f"Expected remaining [5] on L=840, got {rem}")
    check(Fraction(1, orders[5][2]) == Fraction(1, 4) < 1, "Residual p=5 covers only 1/4")

    print(
        f"[PASS] L=120,120 (11,13) Coupled-Fibre Jamison Proof: 55 primes (cofactor=1), "
        f"partition=(15,15,14,11), 0 anomalies, D(c11,11)=7>=2, 14+11=25=2*13-1 => |U|<=1 => "
        f"15+1=16<21=2*11-1 CONTRADICTION; L/143=840 sum(1/e)={float(sum_inv):.6f}<1."
    )


if __name__ == "__main__":
    verify_ag2_13_witness()
    verify_L120120_proof()
