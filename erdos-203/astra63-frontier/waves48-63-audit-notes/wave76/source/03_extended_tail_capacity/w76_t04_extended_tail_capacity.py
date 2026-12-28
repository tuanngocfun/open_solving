#!/usr/bin/env python3
"""Wave 76 Track 4: Extended Distinct-Prime Multiplicity-Cap Cutoff-Free Tail Certificate.

Pure exact integer / Fraction arithmetic (AST 0/0/0: zero float literals,
zero float() calls, zero true-division operators).

Honors ERDOS_REPO_DIR (default: /tmp/repo_w76).
Dynamically verifies:
  1. All 192 exact GCD factorizations in Wave 72 low_order_certificate.json.
  2. Exact primitive-part identity G_prim(e) == prod_{ord(p)=e} p^{v_p(G_e)} on all 192 orders.
  3. All 5/5 strict CRT component gains (with coprime LCM verification).
  4. Wave 75 Council reproduction at widths 8, 16, 32 (basic and distinct/parity).
  5. Wave 75 T07 cofactor tightness check: verifies the abstract q=13 witness [2]+[60]*5+[59]*674
     and shows G(k=59)=1 (q=13) and G_prim capacity(k=42) (q=17) forbid real-prime tightness.
  6. Extended cutoff-free bounds at widths 8, 16, 32, 64, 128 for:
       - G:basic   (e+1)^c <= G_e
       - G:parity  prod_{i=1}^c (1 + e*i*(1 + (e mod 2))) <= G_e
       - G:prime   prod_{i=1}^c P_i <= G_e  (P_i = i-th prime == 1 mod s*e)
       - Gp:prime  prod_{i=1}^c P_i <= G_e^{prim}  (exact primitive part of G_e)
"""
from fractions import Fraction as F
from math import ceil, gcd, isqrt, lcm, prod
from pathlib import Path
import json
import os
import sys
import time

EXPECTED_CFG = [
    (5, 311),
    (7, 879),
    (11, 2923),
    (13, 9933),
    (17, 12026),
    (19, 14772),
]

# Deterministic Miller-Rabin bases valid for all integers n < 318_665_857_834_031_151_167_461.
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 318665857834031151167461

DEFAULT_CERT = str(
    Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76")).joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave72",
        "review",
        "tail",
        "low_order_certificate.json",
    )
)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def is_prime_trial(p):
    return type(p) is int and p >= 2 and all(p % d != 0 for d in range(2, isqrt(p) + 1))


def is_prime_det(n):
    if type(n) is not int or n < 2:
        return False
    for p in MR_BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    require(n < MR_LIMIT, f"Miller-Rabin range exceeded for n={n}")
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        witness = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                witness = False
                break
        if witness:
            return False
    return True


def divisors(e):
    return sorted({v for d in range(1, isqrt(e) + 1) if e % d == 0 for v in (d, e // d)})


def prime_factors_unique(n):
    res = []
    r = 2
    while r * r <= n:
        if n % r == 0:
            res.append(r)
            while n % r == 0:
                n //= r
        r += 1
    if n > 1:
        res.append(n)
    return res


def mult_order(z, p, e):
    for d in divisors(e):
        if pow(z, d, p) == 1:
            return d
    raise ValueError(f"no order dividing {e} for base {z} mod {p}")


def fast_gcd_2_3(e):
    m = (1 << e) - 1
    return gcd(m, pow(3, e, m) - 1)


def primitive_gcd_2_3(e):
    """Return the exact primitive part of G_e = gcd(2^e - 1, 3^e - 1).

    Every prime divisor p of G_e has exact joint order d | e.
    d < e iff there exists a prime r | e with d | (e // r), i.e., p | G_{e // r}.
    Stripping all powers of primes in gcd(g, G_{e // r}) for every prime r | e
    removes exactly the primes with joint order < e (including any LTE lifts),
    leaving precisely prod_{joint_ord(p) == e} p^{v_p(G_e)}.
    """
    g = fast_gcd_2_3(e)
    if g == 1:
        return 1
    for r in prime_factors_unique(e):
        if g == 1:
            break
        gd = fast_gcd_2_3(e // r)
        h = gcd(g, gd)
        while h > 1:
            g //= h
            h = gcd(g, h)
    return g


def crt_components(ks):
    remaining = list(ks)
    groups = []
    while remaining:
        group = [remaining.pop()]
        while True:
            joined = [k for k in remaining if any(gcd(k, x) > 1 for x in group)]
            if not joined:
                break
            for k in joined:
                remaining.remove(k)
            group.extend(joined)
        groups.append(sorted(group))
    return sorted(groups)


def cap_basic(e, g):
    c = 0
    product = 1
    step = e + 1
    while product * step <= g:
        product *= step
        c += 1
    require(product <= g < product * step, "basic capacity bracket")
    return c


def cap_parity(e, g):
    c = 0
    product = 1
    parity = 1 + (e % 2)
    while True:
        factor = 1 + e * (c + 1) * parity
        if product * factor > g:
            require(product <= g < product * factor, "parity capacity bracket")
            return c
        product *= factor
        c += 1


def cap_prime(e, g):
    if g == 1:
        return 0
    step = e * (1 + (e % 2))
    c = 0
    product = 1
    cand = 1 + step
    while product * cand <= g:
        if is_prime_det(cand):
            product *= cand
            c += 1
        cand += step
    # Verify product <= g < product * next_prime_in_progression
    while not is_prime_det(cand):
        cand += step
    require(product <= g < product * cand, "prime-filtered capacity bracket")
    return c


def solve_tail_bound(q, low_ks, t, width, caps):
    require(len(caps) == width, "caps length mismatch")
    slots = list(low_ks)
    for idx, c in enumerate(caps):
        if c > 0:
            slots.extend([t + idx] * c)
    slots.sort()
    tail_k = t + width
    target = F(q - 1)

    def mass(k_count):
        r = min(k_count, len(slots))
        return sum((F(1, k) for k in slots[:r]), F(0)) + F(k_count - r, tail_k)

    lo = 1
    hi = (q - 1) * tail_k
    while lo < hi:
        mid = (lo + hi) // 2
        if mass(mid) >= target:
            hi = mid
        else:
            lo = mid + 1
    gap_prev = target - mass(lo - 1)
    excess = mass(lo) - target
    require(gap_prev > 0 and excess >= 0, f"bad boundary q={q} w={width} K={lo}")
    return lo, gap_prev, excess


def verify_all(cert_path, widths=(8, 16, 32, 64, 128)):
    t_start_ns = time.monotonic_ns()
    rows = json.loads(Path(cert_path).read_text())
    require([(r["q"], r["cutoff"]) for r in rows] == EXPECTED_CFG, "unexpected configuration")

    total_orders = 0
    low_g12_by_q = {}
    crt_gains = []
    prim_mismatches = 0

    for row in rows:
        q, X = row["q"], row["cutoff"]
        Q = q * q
        expected_orders = list(range(Q, X, Q))
        require([e for e, _ in row["orders"]] == expected_orders, f"order coverage q={q}")

        pool = {}
        for e, factors in row["orders"]:
            total_orders += 1
            require(len({p for p, _ in factors}) == len(factors), f"duplicate prime q={q} e={e}")
            require(all(is_prime_trial(p) and type(a) is int and a > 0 for p, a in factors), f"bad factor q={q} e={e}")
            g_exact = fast_gcd_2_3(e)
            require(prod(p ** a for p, a in factors) == g_exact, f"bad gcd product q={q} e={e}")

            prim_from_factors = 1
            for p, a in factors:
                j = lcm(mult_order(2, p, e), mult_order(3, p, e))
                if j == e:
                    prim_from_factors *= p ** a
                if j % Q != 0:
                    continue
                k = j // Q
                a2 = pow(2, k, p)
                a3 = pow(3, k, p)
                if pow(a2, q, p) == 1:
                    slope = None
                else:
                    slopes = [s for s in range(Q) if pow(a2, s, p) == a3]
                    require(len(slopes) == 1, f"slope ambiguity q={q} p={p}")
                    slope = slopes[0]
                entry = (k, slope)
                require(p not in pool or pool[p] == entry, f"low conflict q={q} p={p}")
                pool[p] = entry

            gp_fast = primitive_gcd_2_3(e)
            if gp_fast != prim_from_factors:
                prim_mismatches += 1
                raise ValueError(f"primitive_gcd mismatch at q={q} e={e}: {gp_fast} != {prim_from_factors}")

        g12 = sorted([(k, p) for p, (k, s) in pool.items() if s is not None and s % q in (0, 1)])
        low_g12_by_q[q] = [k for k, _ in g12]

        for fam, ks in [("ANY_D2", sorted(k for k, _ in pool.values())), ("G1G2", low_g12_by_q[q])]:
            comps = crt_components(ks)
            lcms = [lcm(*c) for c in comps]
            for i in range(len(lcms)):
                for j in range(i + 1, len(lcms)):
                    require(gcd(lcms[i], lcms[j]) == 1, f"non-coprime LCMs q={q} fam={fam}")
            charges = [sum((F(1, k) for k in comp), F(0)) for comp in comps]
            total_c = sum(charges, F(0))
            crt_unc = prod(max(F(0), F(1) - c) for c in charges)
            union_unc = max(F(0), F(1) - total_c)
            if len(comps) > 1 and crt_unc > union_unc:
                crt_gains.append((q, fam, comps, crt_unc, crt_unc - union_unc))

    require(total_orders == 192, f"expected 192 orders, got {total_orders}")
    require(prim_mismatches == 0, "primitive_gcd mismatches found")
    require(len(crt_gains) == 5, f"expected 5 CRT gains, got {len(crt_gains)}")

    expected_low = {5: [], 7: [], 11: [], 13: [2, 42, 47], 17: [11, 24], 19: []}
    require(low_g12_by_q == expected_low, f"unexpected low G1/G2 map: {low_g12_by_q}")

    print(f"VERIFIED 192/192 exact GCD factorizations and primitive_gcd identity (0 mismatches)")
    print(f"VERIFIED {len(crt_gains)}/5 strict CRT component gains:")
    for q, fam, comps, crt_unc, gain in crt_gains:
        print(f"  q={q} {fam}: comps={comps} crt_unc={crt_unc} gain={gain}")

    # Verify Wave 75 T07 cofactor tightness warning (no silent pass)
    w_q13 = [2] + [60] * 5 + [59] * 674
    charge_q13 = sum((F(1, k) for k in w_q13), F(0))
    require(len(w_q13) == 680 and charge_q13 - 12 == F(5, 708), "q13 abstract witness")
    for r, v in [(2, 2), (3, 1), (5, 1), (59, 1)]:
        require(sum(1 for k in w_q13 if k % (r ** v) == 0) >= r, f"q13 witness layer {r}^{v}")
    g_q13_k59 = fast_gcd_2_3(169 * 59)
    require(g_q13_k59 == 1, f"expected G(q=13,k=59)==1, got {g_q13_k59}")
    g_q17_k42 = fast_gcd_2_3(289 * 42)
    gp_q17_k42 = primitive_gcd_2_3(289 * 42)
    cap_q17_k42_g = cap_parity(289 * 42, g_q17_k42)
    cap_q17_k42_gp = cap_prime(289 * 42, gp_q17_k42)
    print(
        f"VERIFIED W75 T07 tightness audit: q13 abstract witness excess={charge_q13 - 12}, "
        f"G(q=13,k=59)={g_q13_k59} (real cap=0); "
        f"G(q=17,k=42) parity cap={cap_q17_k42_g}, Gp prime cap={cap_q17_k42_gp}"
    )

    max_w = max(widths)
    t_pre_ns = time.monotonic_ns()
    pre = {}
    for row in rows:
        q, X = row["q"], row["cutoff"]
        Q = q * q
        t = ceil(F(X, Q))
        caps_by_mode = {"G:basic": [], "G:parity": [], "G:prime": [], "Gp:prime": []}
        gp_nonzero = 0
        for k in range(t, t + max_w):
            e = Q * k
            g = fast_gcd_2_3(e)
            gp = primitive_gcd_2_3(e)
            if gp > 1:
                gp_nonzero += 1
            caps_by_mode["G:basic"].append(cap_basic(e, g))
            caps_by_mode["G:parity"].append(cap_parity(e, g))
            caps_by_mode["G:prime"].append(cap_prime(e, g))
            caps_by_mode["Gp:prime"].append(cap_prime(e, gp))
        pre[q] = (t, caps_by_mode, gp_nonzero)
    pre_ms = (time.monotonic_ns() - t_pre_ns) // 1000000
    print(f"Precomputed capacities up to width={max_w} in {pre_ms} ms")

    for w in widths:
        print(f"\n=== WIDTH {w} ===")
        for mode in ("G:basic", "G:parity", "G:prime", "Gp:prime"):
            ks_out = []
            for row in rows:
                q = row["q"]
                t, caps_by_mode, _ = pre[q]
                k_bound, gap_prev, _ = solve_tail_bound(q, low_g12_by_q[q], t, w, caps_by_mode[mode][:w])
                ks_out.append((q, k_bound, gap_prev))
            # Strict reproduction checks against Wave 75 Council tail.md
            vals = [x[1] for x in ks_out]
            if w == 8 and mode == "G:basic":
                require(vals == [82, 153, 329, 770, 795, 882], f"W75 width=8 G:basic mismatch: {vals}")
            if w == 16 and mode == "G:parity":
                require(vals == [107, 196, 404, 859, 919, 1025], f"W75 width=16 G:parity mismatch: {vals}")
            if w == 32 and mode == "G:parity":
                require(vals == [146, 273, 547, 1032, 1163, 1307], f"W75 width=32 G:parity mismatch: {vals}")
                expected_gaps = [
                    F(799741, 41993952),
                    F(2637197, 179071200),
                    F(343169, 152108775),
                    F(8749589376211, 887313518451360),
                    F(58490265641, 23060776939200),
                    F(38502331405, 13952808821952),
                ]
                require([x[2] for x in ks_out] == expected_gaps, "W75 width=32 gap mismatch")
            line = "  ".join(f"q={q}:{k}" for q, k, _ in ks_out)
            print(f"  {mode:9s}: {line}")
            if w in (32, 64, 128) and mode in ("G:prime", "Gp:prime"):
                for q, k, gap in ks_out:
                    print(f"    margin[{mode} w={w} q={q} K-1={k - 1}] = {gap}")

    print("\n=== G_prim NONZERO COUNT IN [t, t + 128) ===")
    for row in rows:
        q = row["q"]
        t, caps_by_mode, gp_nz = pre[q]
        total_slots = sum(caps_by_mode["Gp:prime"])
        print(f"  q={q} (t={t}..{t + max_w - 1}): G_prim>1 count={gp_nz}/{max_w}, total Gp:prime capacity={total_slots}")

    total_ms = (time.monotonic_ns() - t_start_ns) // 1000000
    print(f"\nPASS (total runtime: {total_ms} ms)")


if __name__ == "__main__":
    cert = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_CERT
    verify_all(cert)
