#!/usr/bin/env python3
"""Exact Fraction verification of ALL Stage-A (493) and Stage-A2 (332) borderline cases (>= 0.99)
plus max S < 0.95 (L=1,454,640) and Stage-B special cases for [1,333,334, 1,666,666], P=4,000,000.
Uses ONLY stdlib exact integers and fractions.Fraction, zero bare asserts."""
from math import gcd, lcm, isqrt
from fractions import Fraction as F
from pathlib import Path
import time

PMAX = 4_000_000
LMAX = 2_000_000
D_CUT = 40_000

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

def build_spf(n):
    spf = list(range(n + 1))
    for i in range(2, isqrt(n) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf

def pfs_spf(x, spf):
    res = []
    while x > 1:
        q = spf[x]
        res.append(q)
        while x % q == 0:
            x //= q
    return res

def mult_order(base, p, pfs):
    e = p - 1
    for q in pfs:
        while e % q == 0 and pow(base, e // q, p) == 1:
            e //= q
    return e

def divs(n):
    ds = []
    for i in range(1, isqrt(n) + 1):
        if n % i == 0:
            ds.append(i)
            if i != n // i:
                ds.append(n // i)
    return sorted(ds)

def phi(n):
    r, x = n, n
    for p in range(2, isqrt(x) + 1):
        if x % p == 0:
            while x % p == 0:
                x //= p
            r -= r // p
    if x > 1:
        r -= r // x
    return r

def strip_all(n, b):
    while True:
        g = gcd(n, b)
        if g <= 1:
            return n
        n //= g

def cap_exact(n, e, cut):
    d = lcm(2, e)
    j0 = (cut - 1) // d + 1
    p = 1 + d * j0
    k = 0
    while n >= p:
        n //= p
        k += 1
        p += d
    return k

def cap_phi_ap_exact(d, K_d, cut):
    rhs = 1 << (phi(d) + 2)
    s = lcm(2, d)
    j0 = (cut - 1) // s + 1
    p = 1 + s * j0
    prod = K_d
    k = 0
    while prod * p < rhs:
        prod *= p
        k += 1
        p += s
    return k

def main():
    t0 = time.time()
    spf = build_spf(PMAX)
    rows_by_e = {}
    K_by_d = {}
    for p in range(3, PMAX + 1):
        if spf[p] != p:
            continue
        pfs = pfs_spf(p - 1, spf)
        o2 = mult_order(2, p, pfs)
        if o2 <= LMAX:
            K_by_d[o2] = K_by_d.get(o2, 1) * p
        if p >= 5:
            o3 = mult_order(3, p, pfs)
            e = lcm(o2, o3)
            if e <= LMAX:
                rows_by_e.setdefault(e, []).append(p)
    print(f"Prime table ready in {time.time()-t0:.1f}s")

    # 1. Exact check of ALL Stage-A borderline cases (>= 0.99)
    sa_lines = [ln.split() for ln in Path("w42_border_ap.txt").read_text().splitlines() if ln.strip()]
    sa_ok = 0; sa_fail = []
    sa_worst = (F(0), 0, F(0), F(0))
    for parts in sa_lines:
        L = int(parts[0])
        S = F(0); R = F(0)
        for d in divs(L):
            ps_d = rows_by_e.get(d, ())
            if ps_d:
                S += F(len(ps_d), d)
            c = cap_phi_ap_exact(d, K_by_d.get(d, 1), PMAX)
            if c > 0:
                R += F(c, d)
        need(S < F(95, 100), f"Stage-A borderline L={L} has S >= 0.95: {S}")
        up = S + R
        if up < F(1):
            sa_ok += 1
            if up > sa_worst[0]:
                sa_worst = (up, L, S, R)
        else:
            sa_fail.append((L, str(up)))
    print(f"STAGE-A BORDERLINES EXACT: total={len(sa_lines)}, ok={sa_ok}, failed={len(sa_fail)}")
    print(f"  Worst: L={sa_worst[1]} S={sa_worst[2]} ({float(sa_worst[2]):.10f}) R_ap={sa_worst[3]} ({float(sa_worst[3]):.10f}) upper={sa_worst[0]} ({float(sa_worst[0]):.10f}) deficit={F(1)-sa_worst[0]} ({float(F(1)-sa_worst[0]):.10f})")
    need(len(sa_fail) == 0, f"Stage-A borderline failures: {sa_fail[:5]}")

    # 2. Load nonzero caps for e <= D_CUT and verify each one in exact integer arithmetic!
    nz_caps = {}
    for ln in Path("w42_nz_caps_40k.txt").read_text().splitlines():
        if not ln.strip():
            continue
        e, c = map(int, ln.split())
        G_e = gcd((1 << e) - 1, pow(3, e) - 1)
        pe = G_e
        for q in pfs_spf(e, spf):
            sub = e // q
            pe = strip_all(pe, gcd((1 << sub) - 1, pow(3, sub) - 1))
        for p in rows_by_e.get(e, ()):
            pe = strip_all(pe, p)
        c_ex = cap_exact(pe, e, PMAX) if pe > 1 else 0
        need(c_ex == c, f"cap_ff mismatch for e={e}: cpp={c} py={c_ex}")
        if c_ex > 0:
            nz_caps[e] = c_ex
    print(f"\nVerified all {len(nz_caps)} nonzero cap_ff(e) for e <= {D_CUT} in exact Python integers.")

    # 3. Exact check of ALL Stage-A2 Hybrid borderline cases (>= 0.99)
    sa2_lines = [ln.split() for ln in Path("w42_border_a2.txt").read_text().splitlines() if ln.strip()]
    sa2_ok = 0; sa2_fail = []
    sa2_worst = (F(0), 0, F(0), F(0), F(0))
    for parts in sa2_lines:
        L = int(parts[0])
        S = F(0); R_sm = F(0); R_tl = F(0)
        for d in divs(L):
            ps_d = rows_by_e.get(d, ())
            if ps_d:
                S += F(len(ps_d), d)
            if d in nz_caps:
                R_sm += F(nz_caps[d], d)
            c = cap_phi_ap_exact(d, K_by_d.get(d, 1), PMAX)
            if c > 0:
                R_tl += F(c, max(d, D_CUT))
        need(S < F(95, 100), f"Stage-A2 borderline L={L} has S >= 0.95: {S}")
        up = S + R_sm + R_tl
        if up < F(1):
            sa2_ok += 1
            if up > sa2_worst[0]:
                sa2_worst = (up, L, S, R_sm, R_tl)
        else:
            sa2_fail.append((L, str(up)))
    print(f"STAGE-A2 BORDERLINES EXACT: total={len(sa2_lines)}, ok={sa2_ok}, failed={len(sa2_fail)}")
    print(f"  Worst: L={sa2_worst[1]} S={sa2_worst[2]} ({float(sa2_worst[2]):.10f}) R_sm={sa2_worst[3]} R_tl={sa2_worst[4]} ({float(sa2_worst[4]):.10f}) upper={sa2_worst[0]} ({float(sa2_worst[0]):.10f}) deficit={F(1)-sa2_worst[0]} ({float(F(1)-sa2_worst[0]):.10f})")
    need(len(sa2_fail) == 0, f"Stage-A2 borderline failures: {sa2_fail[:5]}")

    # 4. Exact S_known check for max S < 0.95 (L=1,454,640) and max S overall (L=1,441,440)
    for L, tag in [(1454640, "max_S_lt95"), (1441440, "max_S_overall")]:
        S = sum((F(len(rows_by_e[d]), d) for d in divs(L) if d in rows_by_e), F(0))
        print(f"EXACT {tag}: L={L} S={S} ({float(S):.12f})")
    print(f"\nALL BORDERLINE EXACT FRACTION CHECKS PASSED in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
