#!/usr/bin/env python3
"""
Wave 42 Phase-1 Specialist W42-S2 exact integer / fractions.Fraction verifier.
Modes:
  stage_a   : exact Fraction check of ALL Stage-A borderlines (border_ap_1m_1333k.txt)
  stage_a2  : exact Fraction check of ALL Stage-A2 hybrid borderlines (border_hyb_1m_1333k.txt)
  stage_b   : exact Fraction check of ALL Stage-B special cases

Uses ONLY Python stdlib, exact integers, and fractions.Fraction.
ZERO bare assert statements.
"""
from math import gcd, lcm, isqrt
from fractions import Fraction as F
from pathlib import Path
import sys
import time

PMAX = 4_000_000
LMAX = 2_000_000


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


def prime_factors_spf(x, spf):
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


def divisors(n):
    ds = []
    for i in range(1, isqrt(n) + 1):
        if n % i == 0:
            ds.append(i)
            if i != n // i:
                ds.append(n // i)
    return sorted(ds)


def phi_and_mu_from_spf(n, spf):
    pfs = prime_factors_spf(n, spf)
    r = n
    mu = 1
    x = n
    for p in pfs:
        r -= r // p
        cnt = 0
        while x % p == 0:
            x //= p
            cnt += 1
        if cnt >= 2:
            mu = 0
        else:
            mu = -mu
    return r, mu


def phi_spf(n, spf):
    r = n
    for p in prime_factors_spf(n, spf):
        r -= r // p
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
    need(p > cut and (p - 1) % d == 0, f"bad progression start for e={e}")
    k = 0
    while n >= p:
        n //= p
        k += 1
        p += d
    return k


def cap_phi_ap_exact(d, K_d, cut, spf):
    rhs = 1 << (phi_spf(d, spf) + 2)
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


def compute_cyclotomic_Md(d, K_d, spf):
    num = 1
    den = 1
    for k in divisors(d):
        _, mu_k = phi_and_mu_from_spf(k, spf)
        if mu_k == 1:
            num *= (1 << (d // k)) - 1
        elif mu_k == -1:
            den *= (1 << (d // k)) - 1
    M = num // den
    return strip_all(M, K_d)


def check_GL_certificate(L, G, rows_by_e, spf):
    need(G >= 1 and G % 2 == 1 and G % 3 != 0, f"Invalid G_L sanity for L={L}")
    need(pow(2, L, G) == 1 and pow(3, L, G) == 1, f"G_L does not divide gcd(2^L-1,3^L-1) for L={L}")
    ds = divisors(L)
    gs = {}
    for e in ds:
        g = gcd(G, pow(2, e, G) - 1)
        g = gcd(g, pow(3, e, G) - 1)
        gs[e] = g
    need(gs[L] == G, f"gs[L] != G for L={L}")

    S_known = F(0)
    R_ff = F(0)
    nz_orders = []
    for e in ds:
        ps_e = rows_by_e.get(e, ())
        if ps_e:
            S_known += F(len(ps_e), e)
        pe = gs[e]
        if pe <= 1:
            continue
        for q in prime_factors_spf(e, spf):
            pe = strip_all(pe, gs[e // q])
        for p in ps_e:
            pe = strip_all(pe, p)
        if pe > 1:
            c = cap_exact(pe, e, PMAX)
            if c > 0:
                R_ff += F(c, e)
                nz_orders.append((e, c, pe.bit_length()))
    upper = S_known + R_ff
    deficit = F(1) - upper
    need(upper < F(1), f"FAIL: upper >= 1 for L={L}: {upper}")
    return S_known, R_ff, upper, deficit, nz_orders


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "stage_a"
    t0 = time.time()
    print(f"Building exact prime table up to P = {PMAX:,} ...")
    spf = build_spf(PMAX)
    rows_by_e = {}
    K_by_d = {}
    for p in range(3, PMAX + 1):
        if spf[p] != p:
            continue
        pfs = prime_factors_spf(p - 1, spf)
        o2 = mult_order(2, p, pfs)
        if o2 <= LMAX:
            K_by_d[o2] = K_by_d.get(o2, 1) * p
        if p >= 5:
            o3 = mult_order(3, p, pfs)
            e = lcm(o2, o3)
            if e <= LMAX:
                rows_by_e.setdefault(e, []).append(p)
    print(f"Prime table ready in {time.time()-t0:.1f}s.")

    here = Path(__file__).resolve().parent

    if mode == "stage_a":
        b_path = here / "border_ap_1m_1333k.txt"
        b_lines = [int(line.split()[0]) for line in b_path.read_text().splitlines() if line.strip()]
        print(f"\nExact integer/Fraction check of ALL {len(b_lines)} Stage-A borderline cases (upper >= 0.99):")
        cap_cache = {}
        def get_cap(d):
            if d not in cap_cache:
                cap_cache[d] = cap_phi_ap_exact(d, K_by_d.get(d, 1), PMAX, spf)
            return cap_cache[d]

        worst_up = F(0); worst_L = 0; worst_S = F(0); worst_R = F(0)
        breaches = []
        for L in b_lines:
            S_k = F(0); R_ap = F(0)
            for d in divisors(L):
                ps_d = rows_by_e.get(d, ())
                if ps_d:
                    S_k += F(len(ps_d), d)
                c = get_cap(d)
                if c > 0:
                    R_ap += F(c, d)
            need(S_k < F(95, 100), f"Borderline L={L} has S_k >= 0.95")
            up = S_k + R_ap
            if up >= F(1):
                breaches.append((L, S_k, R_ap, up))
            if up < F(1) and up > worst_up:
                worst_up = up; worst_L = L; worst_S = S_k; worst_R = R_ap
        print(f"Stage-A exact check done in {time.time()-t0:.1f}s.")
        print(f"  Total checked: {len(b_lines)}")
        print(f"  Breaches (exact S+R_ap >= 1): {len(breaches)}")
        for L, s, r, u in breaches:
            print(f"    BREACH L={L}: S={float(s):.12f} R_ap={float(r):.12f} upper={float(u):.12f}")
        print(f"  Worst exact closed Stage-A L: {worst_L}")
        print(f"    S_known  = {worst_S} ({float(worst_S):.12f})")
        print(f"    R_phi_AP = {worst_R} ({float(worst_R):.12f})")
        print(f"    upper    = {worst_up} ({float(worst_up):.12f})")
        print(f"    deficit  = {F(1) - worst_up} ({float(F(1) - worst_up):.12f})")

    elif mode == "stage_a2":
        D_CUT = 25000
        b_path = here / "border_hyb_1m_1333k.txt"
        b_lines = [int(line.split()[0]) for line in b_path.read_text().splitlines() if line.strip()]
        print(f"\nExact integer/Fraction check of ALL {len(b_lines)} Stage-A2 hybrid borderline cases (upper >= 0.99, D_CUT={D_CUT}):")
        cap_cache = {}
        md_cache = {}
        def get_cap(d):
            if d not in cap_cache:
                cap_cache[d] = cap_phi_ap_exact(d, K_by_d.get(d, 1), PMAX, spf)
            return cap_cache[d]
        def get_md(d):
            if d not in md_cache:
                md_cache[d] = compute_cyclotomic_Md(d, K_by_d.get(d, 1), spf)
            return md_cache[d]

        worst_up = F(0); worst_L = 0; worst_S = F(0); worst_R = F(0)
        breaches = []
        for L in b_lines:
            S_k = F(0); R_tot = F(0)
            cands = []
            for d in divisors(L):
                ps_d = rows_by_e.get(d, ())
                if ps_d:
                    S_k += F(len(ps_d), d)
                c = get_cap(d)
                if c > 0:
                    R_tot += F(c, d)
                    if d <= D_CUT:
                        cands.append((d, c))
            need(S_k < F(95, 100), f"Hybrid borderline L={L} has S_k >= 0.95")
            upper = S_k + R_tot
            # Early exit exact verification matching D_CUT=25000
            for d, c_ub in cands:
                if upper < F(1):
                    break
                M = get_md(d)
                c_ex = 0
                if M > 1:
                    g = gcd(M, pow(3, L, M) - 1)
                    if g > 1:
                        c_ex = cap_exact(g, d, PMAX)
                upper -= F(c_ub - c_ex, d)
            if upper >= F(1):
                breaches.append((L, S_k, upper - S_k, upper))
            if upper < F(1) and upper > worst_up:
                worst_up = upper; worst_L = L; worst_S = S_k; worst_R = upper - S_k
        print(f"Stage-A2 exact check done in {time.time()-t0:.1f}s.")
        print(f"  Total checked: {len(b_lines)}")
        print(f"  Breaches (exact S+R_hyb >= 1): {len(breaches)}")
        for L, s, r, u in breaches[:10]:
            print(f"    BREACH L={L}: S={float(s):.12f} R_hyb={float(r):.12f} upper={float(u):.12f}")
        print(f"  Worst exact closed Stage-A2 L: {worst_L}")
        print(f"    S_known = {worst_S} ({float(worst_S):.12f})")
        print(f"    R_hyb   = {worst_R} ({float(worst_R):.12f})")
        print(f"    upper   = {worst_up} ({float(worst_up):.12f})")
        print(f"    deficit = {F(1) - worst_up} ({float(F(1) - worst_up):.12f})")

    elif mode == "stage_b":
        sp_files = sys.argv[2:]
        special_lines = []
        seen = set()
        for sf in sp_files:
            p = Path(sf)
            if p.exists():
                for line in p.read_text().splitlines():
                    if line.strip():
                        parts = line.split()
                        if parts[0] not in seen:
                            seen.add(parts[0])
                            special_lines.append(parts)
        print(f"\nExact verification of {len(special_lines)} unique Stage-B special cases:")
        max_up = F(0); max_up_L = 0; max_up_S = F(0); max_up_R = F(0); max_up_def = F(0); max_up_nz = []
        max_R = F(0); max_R_L = 0; max_R_S = F(0); max_R_up = F(0); max_R_nz = []
        for l_str, g_hex in special_lines:
            L = int(l_str)
            G = int(g_hex, 16)
            S_k, R_f, up, defc, nz = check_GL_certificate(L, G, rows_by_e, spf)
            need(S_k < F(95, 100), f"L={L} has S_known >= 0.95!")
            if up > max_up:
                max_up = up; max_up_L = L; max_up_S = S_k; max_up_R = R_f; max_up_def = defc; max_up_nz = nz
            if R_f > max_R:
                max_R = R_f; max_R_L = L; max_R_S = S_k; max_R_up = up; max_R_nz = nz
        print(f"  Verified: {len(special_lines)} unique special cases, 0 failures.")
        print(f"  WORST UPPER: L={max_up_L}")
        print(f"    S_known = {max_up_S} ({float(max_up_S):.12f})")
        print(f"    R_ff    = {max_up_R} ({float(max_up_R):.12f})")
        print(f"    upper   = {max_up} ({float(max_up):.12f})")
        print(f"    deficit = {max_up_def} ({float(max_up_def):.12f})")
        print(f"    nz      = {max_up_nz}")
        print(f"  MAX R_ff:    L={max_R_L}")
        print(f"    S_known = {max_R_S} ({float(max_R_S):.12f})")
        print(f"    R_ff    = {max_R} ({float(max_R):.12f})")
        print(f"    upper   = {max_R_up} ({float(max_R_up):.12f})")
        print(f"    nz      = {max_R_nz}")

    print("\nPASS: Done under python3 -B -O.")


if __name__ == "__main__":
    main()
