#!/usr/bin/env python3
"""Exact support-correct residue-geometric tail check beyond [0,24]x[0,16] for q=11..23.
Pure integer / Fraction arithmetic (S=10^24), zero float literals, python3 -O safe.
"""
import sys
import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from pathlib import Path

BASE = Path("/working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/redteam_w28")
PRIOR = BASE / "prior_w21"
sys.path.insert(0, str((PRIOR / "w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine").resolve()))
import w15b03_heavy16 as h

RHO = {
    (x["A"], x["B"]): F(x["rho_exact"])
    for x in json.loads((PRIOR / "w17audit/deliver/rho_table.json").read_text())["buckets"].values()
}
OLD = {
    r["q"]: r
    for r in json.loads(next(PRIOR.rglob("w21a01_modelb_head_q11_23_results.json")).read_text())["rows_primary"]
}
S = 10**24
D = F(20, 17)
DELTA = F(3, 20)
AMAX, BMAX = 24, 16


def floor_S(z: F) -> int:
    return (z.numerator * S) // z.denominator


def ceil_S(z: F) -> int:
    return -((-(z.numerator * S)) // z.denominator)


@lru_cache(None)
def isprime(p: int) -> bool:
    if p < 2:
        return False
    for r in h.primes_upto(3200):
        if r * r > p:
            return True
        if p % r == 0:
            return p == r
    raise RuntimeError("primality range")


@lru_cache(None)
def h_div(fac, case):
    out = [(1, F(1))]
    for r, v in fac:
        if r < 5 or (case == 1 and r < 11):
            continue
        inv = F(1) if r < 11 else 1 / D
        opts = [(r**j, inv * (r**j - r ** (j - 1)) if j > 1 else inv * r - 1) for j in range(1, v + 1)]
        out += [(d * p, hv * hp) for d, hv in out for p, hp in opts]
    return tuple(out)


def mult_order(base: int, mod: int) -> int:
    val = base % mod
    k = 1
    while val != 1:
        val = (val * base) % mod
        k += 1
    return k


def run_q(q: int, E: int = 5_000_000):
    M = OLD[q]["M"]
    T2 = mult_order(2, M)
    T3 = mult_order(3, M)
    # In the tail a >= AMAX+1 (resp. b >= BMAX+1), all bad rows have a_bad <= AMAX, b_bad <= BMAX.
    # For a_bad <= AMAX and a_new >= AMAX+1, max(a_bad, a_new) = a_new, and min(a_new, 4) = 4.
    # Thus f(max(a_bad, a_new), max(b_bad, b_new)) = rho(4, min(max(b_bad, b_new), 2)) / (2^a_new * 3^max(b_bad, b_new)).
    # For a_new >= AMAX+1: sum_{m>=0} 2^{-(AMAX+1+r+m*T2)} = 2^{-(AMAX+1+r)} / (1 - 2^{-T2}).
    # Similarly for b_new >= BMAX+1: sum_{m>=0} 3^{-(BMAX+1+s+m*T3)} = 3^{-(BMAX+1+s)} / (1 - 3^{-T3}).
    geom2 = F(1, 1) / (1 - F(1, 2**T2))
    geom3 = F(1, 1) / (1 - F(1, 3**T3))

    us = {}
    bad_tot = [defaultdict(F), defaultdict(F)]
    hh = [{}, {}]
    # Note: cross overlap K(A, B) has NO new tail terms because both endpoints are finite bad rows (a <= AMAX, b <= BMAX)!
    # Therefore, adding disjoint generic partner rows X in the tail adds EXACTLY:
    #   2 * sum_d hh[0][d] * bad_tot[0][d] * X_geo[0][d]
    # + 2 * D * sum_d hh[1][d] * bad_tot[1][d] * X_geo[1][d]
    # where X_geo weights each new (a,b) by the exact tail kernel 1/(2^a * 3^b) * rho(min(A,4), min(B,2))!
    # Wait: for the b_new <= BMAX strip (a_new >= AMAX+1), max(b_bad, b_new) depends on b_bad!
    # So we track bad by b_bad (for tail1) and by a_bad (for tail2), and total (for corner tail3).
    bad_by_b = [defaultdict(lambda: defaultdict(F)) for _ in range(2)]
    bad_by_a = [defaultdict(lambda: defaultdict(F)) for _ in range(2)]

    for e, fac in h.smooth_orders(q, E):
        v = dict(fac)
        a, b = v.get(2, 0), v.get(3, 0)
        u = e // (2**a * 3**b)
        odd = tuple((r, k) for r, k in fac if r >= 5)
        j = bool(5 in v or 7 in v)
        w = D ** sum(r >= 11 for r, k in odd) / F(u)
        us[u] = (odd, j, w)
        n = 0
        for i in h.branches(a, b):
            p = i * e + 1
            if gcd(p, M) != 1:
                continue
            if not isprime(p) or pow(2, e, p) != 1 or pow(3, e, p) != 1 or any(
                pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, k in fac + ((q, 1),)
            ):
                n += 1
        if not n:
            continue
        if j:
            for d, hv in h_div(odd, 2):
                hh[1][d] = hv
                bad_tot[1][d] += n * w
                bad_by_b[1][d][b] += n * w
                bad_by_a[1][d][a] += n * w
        else:
            for d, hv in h_div(odd, 1):
                hh[0][d] = hv
                bad_tot[0][d] += n * w
                bad_by_b[0][d][b] += n * w
                bad_by_a[0][d][a] += n * w

    # Compute exact residue-geometric sums of partner weights X over the 3 tails:
    # Tail 1: a >= AMAX+1 (mod T2), 0 <= b <= BMAX
    # Tail 2: 0 <= a <= AMAX, b >= BMAX+1 (mod T3)
    # Tail 3: a >= AMAX+1 (mod T2), b >= BMAX+1 (mod T3)
    # Notice branches(a, b) for a>=4, b>=2 depends on parity/mod? Let's check:
    # In w15b03_heavy16, branches(a, b) for a>=3, b>=2 is constant? Let's just loop r in range(T2), s in range(T3)!
    X_t1 = [defaultdict(lambda: defaultdict(F)) for _ in range(2)]  # [case][d][b_new] -> sum w*n*2^{-a}
    X_t2 = [defaultdict(lambda: defaultdict(F)) for _ in range(2)]  # [case][d][a_new] -> sum w*n*3^{-b}
    X_t3 = [defaultdict(F) for _ in range(2)]  # [case][d] -> sum w*n*2^{-a}*3^{-b}

    pow2_M = [pow(2, AMAX + 1 + r, M) for r in range(T2)]
    pow3_M = [pow(3, BMAX + 1 + s, M) for s in range(T3)]
    wt2_r = [geom2 / F(2 ** (AMAX + 1 + r), 1) for r in range(T2)]
    wt3_s = [geom3 / F(3 ** (BMAX + 1 + s), 1) for s in range(T3)]

    for u, (fac, j, w) in us.items():
        uM = u % M
        ds = [[d for d, hv in h_div(fac, case) if d in bad_tot[case - 1]] for case in (1, 2)]
        if not ds[0] and not ds[1]:
            continue
        w0 = w * (D if j else 1)
        w1 = w
        # Tail 1: a >= AMAX+1, 0 <= b <= BMAX
        for b in range(BMAX + 1):
            br = h.branches(AMAX + 1, b)
            p3 = pow(3, b, M) * uM % M
            acc = F(0)
            for r in range(T2):
                eM = pow2_M[r] * p3 % M
                n = sum(gcd(i * eM + 1, M) == 1 for i in br)
                if n:
                    acc += n * wt2_r[r]
            if acc:
                for d in ds[0]:
                    X_t1[0][d][b] += w0 * acc
                for d in ds[1]:
                    X_t1[1][d][b] += w1 * acc
        # Tail 2: 0 <= a <= AMAX, b >= BMAX+1
        for a in range(AMAX + 1):
            br = h.branches(a, BMAX + 1)
            p2 = pow(2, a, M) * uM % M
            acc = F(0)
            for s in range(T3):
                eM = p2 * pow3_M[s] % M
                n = sum(gcd(i * eM + 1, M) == 1 for i in br)
                if n:
                    acc += n * wt3_s[s]
            if acc:
                for d in ds[0]:
                    X_t2[0][d][a] += w0 * acc
                for d in ds[1]:
                    X_t2[1][d][a] += w1 * acc
        # Tail 3: corner (a >= AMAX+1, b >= BMAX+1)
        br = h.branches(AMAX + 1, BMAX + 1)
        acc3 = F(0)
        for r in range(T2):
            p2u = pow2_M[r] * uM % M
            wr = wt2_r[r]
            for s in range(T3):
                eM = p2u * pow3_M[s] % M
                n = sum(gcd(i * eM + 1, M) == 1 for i in br)
                if n:
                    acc3 += n * wr * wt3_s[s]
        if acc3:
            for d in ds[0]:
                X_t3[0][d] += w0 * acc3
            for d in ds[1]:
                X_t3[1][d] += w1 * acc3

    extra = F(0)
    rho42 = RHO[(4, 2)]
    for case in (0, 1):
        fac_case = D if case == 1 else F(1)
        s_case = F(0)
        for d, hd in hh[case].items():
            # Tail 1
            t1 = F(0)
            for bb, wb in bad_by_b[case][d].items():
                for bn, xn in X_t1[case][d].items():
                    B = max(bb, bn)
                    t1 += wb * xn * RHO[(4, min(B, 2))] / F(3**B, 1)
            # Tail 2
            t2 = F(0)
            for aa, wa in bad_by_a[case][d].items():
                for an, xn in X_t2[case][d].items():
                    A = max(aa, an)
                    t2 += wa * xn * RHO[(min(A, 4), 2)] / F(2**A, 1)
            # Tail 3
            t3 = bad_tot[case][d] * X_t3[case][d] * rho42
            s_case += hd * (t1 + t2 + t3)
        extra += 2 * fac_case * s_case

    print(f"q={q} M={M} T2={T2} T3={T3} extra_geo_tail_floor_S={floor_S(extra)} extra_geo_tail_ceil_S={ceil_S(extra)}")
    return extra


if __name__ == "__main__":
    # First check branches(a, b) is independent of (a,b) for a>=4, b>=2
    b_ref = h.branches(4, 2)
    assert all(h.branches(a, b) == b_ref for a in range(4, 20) for b in range(2, 10))
    tot = F(0)
    for q in [11, 13, 17, 19, 23]:
        tot += run_q(q)
    print(f"TOTAL extra_geo_tail q=11..23 floor_S = {floor_S(tot)} ceil_S = {ceil_S(tot)}")
