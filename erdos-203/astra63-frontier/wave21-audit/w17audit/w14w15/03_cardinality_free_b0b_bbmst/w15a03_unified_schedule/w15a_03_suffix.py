#!/usr/bin/env python3
"""Exact single-law suffix upper bounds for delta_tail in {0.08, 0.10, 0.12, 0.15, 0.18, 0.20}.

Follows Codex Wave 14 tail_upper.py:
- Directed integer ceiling rounding at S = 10**24.
- Sieve through X = 50,000,000 (3,001,134 primes).
- Rosser-Schoenfeld (1962) Thm 7 with exponent k=4 (verified locally for all 6 deltas at r >= 5).
- Records exact finite-sum numerators at q_0 in {25k, 50k, 100k, 200k, 500k} and final prod at X.
- Also records exact prefix product P_{23}(D_tail) so Phi = P_{23}(D_head) / P_{23}(D_tail) is exact.
"""
import json
from fractions import Fraction as F
from math import isqrt
from time import perf_counter

S = 10**24
X = 50_000_000
Q0_LIST = [25_000, 50_000, 100_000, 200_000, 500_000]
DELTAS = [F(8, 100), F(10, 100), F(12, 100), F(15, 100), F(18, 100), F(20, 100)]

def ceil_div(a, b):
    return (a + b - 1) // b

def verify_local_k4(delta):
    """Verify F_r(D) * (1 - 1/r)^4 <= 1 for all r >= 5 where D = 1/(1-delta).
    Let D = u/v. Clearing denominators v*r^4*(r-1)^2 > 0:
      v*r^4*(r-1)^2 - [v*(r-1)^2 + u*(3r-1)]*(r-1)^4 >= 0
    Factor out (r-1)^2 > 0:
      P(r) = v*r^4 - [v*(r-1)^2 + u*(3r-1)]*(r-1)^2.
    Evaluate at r=5 and check coefficients of P(5+t) for t >= 0!
    """
    D = F(1, 1 - delta)
    u, v = D.numerator, D.denominator
    # Expand P(r) as polynomial in r using integer lists [c0, c1, c2, c3, c4]
    def poly_mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                out[i + j] += ai * bj
        return out
    def poly_sub(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]
    r_m_1 = [-1, 1]
    r_m_1_sq = poly_mul(r_m_1, r_m_1)
    # v*r^4 - v*(r-1)^4 - u*(3r-1)*(r-1)^2
    term1 = [0, 0, 0, 0, v]
    term2 = [v * c for c in poly_mul(r_m_1_sq, r_m_1_sq)]
    term3 = [u * c for c in poly_mul([-1, 3], r_m_1_sq)]
    P = poly_sub(poly_sub(term1, term2), term3)
    # Shift r = 5 + t: P(5+t)
    coeffs_t = []
    # Repeated Horner synthetic division by (r-5)
    cur = P[:]
    while cur:
        # evaluate cur(5) and quotient
        val = 0
        q = [0] * (len(cur) - 1)
        for i in range(len(cur) - 1, -1, -1):
            val = val * 5 + cur[i]
            if i > 0:
                q[i - 1] = val
        coeffs_t.append(val)
        cur = q
    ok = all(c >= 0 for c in coeffs_t) and coeffs_t[0] > 0
    return ok, P, coeffs_t

def main():
    t0 = perf_counter()
    for d in DELTAS:
        ok, P, ct = verify_local_k4(d)
        assert ok, f"Local k=4 bound failed for delta={d}: {ct}"
        print(f"Verified local k=4 for delta={d} (D={F(1,1-d)}): P(5+t) coeffs={ct}")

    keep = bytearray(b'\1') * (X + 1)
    keep[:2] = b'\0\0'
    for r in range(2, isqrt(X) + 1):
        if keep[r]:
            keep[r * r::r] = b'\0' * ((X - r * r) // r + 1)
    print(f"Sieve complete in {perf_counter() - t0:.2f}s", flush=True)

    n_d = len(DELTAS)
    # Use integer u, v for D_r = u / v
    uv = [(F(1, 1 - d).numerator, F(1, 1 - d).denominator) for d in DELTAS]
    prods = [S] * n_d
    # raws[i][j] corresponds to delta DELTAS[i] and cutoff Q0_LIST[j]
    raws = [[0] * len(Q0_LIST) for _ in range(n_d)]
    # Exact prefix product through r=23 (as Fraction)
    prefix23 = [F(1)] * n_d

    count = 0
    r = keep.find(1, 2)
    while r >= 0:
        count += 1
        if r >= 5:
            rm1_sq = (r - 1) * (r - 1)
            three_r_m1 = 3 * r - 1
            for i in range(n_d):
                u, v = uv[i]
                p = prods[i]
                if r >= Q0_LIST[0]:
                    q_term = ceil_div(p, rm1_sq)
                    for j, q0 in enumerate(Q0_LIST):
                        if r >= q0:
                            raws[i][j] += q_term
                        else:
                            break
                den = v * rm1_sq
                prods[i] = ceil_div(p * (den + u * three_r_m1), den)
                if r <= 23:
                    prefix23[i] *= F(den + u * three_r_m1, den)
        r = keep.find(1, r + 1)

    assert count == 3_001_134, f"Expected 3001134 primes, got {count}"
    # Sanity check against Codex Wave 14 delta=15/100 (index 3)
    assert prods[3] == 3370970502813701229545391214, f"Codex prod mismatch: {prods[3]}"
    assert raws[3][1] == 1378295643518737682767, f"Codex raw50k mismatch: {raws[3][1]}"
    print("EXACT MATCH with Codex Wave 14 tail_upper.py at delta=0.15!", flush=True)

    # RS Thm 7 remainder constants (same for all 6 deltas since k=4)
    assert 11**17 < X * 4**17
    R = F(579, 577)**4
    I = F(1, X) * sum([F(1), F(4, 17), F(12, 17**2), F(24, 17**3), F(24, 17**4)])
    common_rem_fac = R * F(X, X - 1)**2 * I

    out = {
        "S": str(S),
        "X": X,
        "prime_count": count,
        "q0_list": Q0_LIST,
        "deltas": [str(d) for d in DELTAS],
        "common_rem_fac": [str(common_rem_fac.numerator), str(common_rem_fac.denominator)],
        "entries": {}
    }

    D0 = F(5184, 2257)
    C_eff = F(73423, 2257)
    print("\n=== Uninflated (Phi=1) Single-Law Anchor-Aware Suffix Bounds (C_eff = 73423/2257) ===")
    for i, d in enumerate(DELTAS):
        rem = F(prods[i], S) * common_rem_fac
        denom = 4 * d * (1 - d)
        fac = C_eff / denom
        entry = {
            "delta": str(d),
            "D": str(F(1, 1 - d)),
            "prod_X": str(prods[i]),
            "prefix23_num": str(prefix23[i].numerator),
            "prefix23_den": str(prefix23[i].denominator),
            "raw_by_q0": {str(q0): str(raws[i][j]) for j, q0 in enumerate(Q0_LIST)},
            "uninflated_suffix_ceil_1e12": {}
        }
        row = []
        for j, q0 in enumerate(Q0_LIST):
            tot = fac * (F(raws[i][j], S) + rem)
            c12 = ceil_div(tot.numerator * 10**12, tot.denominator)
            entry["uninflated_suffix_ceil_1e12"][str(q0)] = c12
            row.append(f"{q0//1000}k: {c12/1e12:.6f}")
        print(f"delta={float(d):.2f} (D={float(F(1,1-d)):.4f}) | " + " | ".join(row))
        out["entries"][str(d)] = entry

    with open("/working_dir/c_96aefb9049c5cf99/suffix_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved suffix_data.json in {perf_counter() - t0:.2f}s total.")

if __name__ == "__main__":
    main()
