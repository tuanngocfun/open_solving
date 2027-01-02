#!/usr/bin/env python3
"""
Wave 103 Track 6: H3 Algebra-to-Actual-Prime Transfer & Obstruction Bridge.

Portable, exact integer/modular verification of the prime-transfer theorem
bridging the characteristic-0 H3 binomial matrix determinant
    D(r, eps) = 2 * r^2 * (2*r + 1) * eps * (1 - eps)
(equivalently unnormalized det[B, C, D] = 2 * r^2 * (2*r + 1) * (m - 1) * m^(3d - 2r - 2))
to actual primes p (5 <= p <= 10,000) under the real multiplicative group
constraint eps == -2^a * 3^b (mod p), i.e., m == -2^{-a} * 3^{-b} (mod p).

Portability & hygiene:
  - ZERO hardcoded temp paths (--out is optional; writes JSON to stdout if omitted).
  - ZERO assert statements (uses explicit require()).
  - Clean under both `python3 -B` and `python3 -BO`.
  - Pure standard library exact integer/modular arithmetic (no floating point).
"""

import argparse
import json
import math
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


def sieve_primes(limit):
    if limit < 2:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = 0
    is_prime[1] = 0
    root = math.isqrt(limit)
    for i in range(2, root + 1):
        if is_prime[i]:
            start = i * i
            is_prime[start : limit + 1 : i] = b"\x00" * (((limit - start) // i) + 1)
    return [p for p in range(2, limit + 1) if is_prime[p]]


def prime_factors_distinct(n):
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors.append(n)
    return factors


def multiplicative_order(base, mod, totient_factors):
    if math.gcd(base, mod) != 1:
        raise RuntimeError(f"gcd({base}, {mod}) != 1")
    order = mod - 1
    for q in totient_factors:
        while order % q == 0 and pow(base, order // q, mod) == 1:
            order //= q
    return order


def det3_cols(col_a, col_b, col_c):
    return (
        col_a[0] * col_b[1] * col_c[2]
        + col_a[1] * col_b[2] * col_c[0]
        + col_a[2] * col_b[0] * col_c[1]
        - col_a[0] * col_b[2] * col_c[1]
        - col_a[2] * col_b[1] * col_c[0]
        - col_a[1] * col_b[0] * col_c[2]
    )


def det3_cols_mod(col_a, col_b, col_c, p):
    return det3_cols(col_a, col_b, col_c) % p


def orig_col_int(cp, dp, m):
    """Exact integer column K(s, cp+dp-s, cp, dp) for s=0,1,2 from (x+y)^cp (x+m*y)^dp."""
    col = []
    for s in range(3):
        val = 0
        lo = max(0, s - cp)
        hi = min(s, dp)
        for l in range(lo, hi + 1):
            val += math.comb(cp, s - l) * math.comb(dp, l) * (m ** (dp - l))
        col.append(val)
    return col


def orig_col_mod(cp, dp, m, p):
    """Modular column K(s, cp+dp-s, cp, dp) mod p for s=0,1,2."""
    col = []
    for s in range(3):
        val = 0
        lo = max(0, s - cp)
        hi = min(s, dp)
        for l in range(lo, hi + 1):
            term = math.comb(cp, s - l) * math.comb(dp, l) * pow(m, dp - l, p)
            val = (val + term) % p
        col.append(val)
    return col


def norm_col_mod(cp, dp, eps, p):
    """Normalized column F(cp, dp) = (1, cp + dp*eps, C(cp,2) + cp*dp*eps + C(dp,2)*eps^2) mod p."""
    c0 = 1 % p
    c1 = (cp + dp * eps) % p
    c2 = (math.comb(cp, 2) + cp * dp * eps + math.comb(dp, 2) * eps * eps) % p
    return [c0, c1, c2]


def norm_a_col_mod(c, d, eps, p):
    """Normalized weight-2 right-hand-side column A_s = U_{s+2}(c, d) mod p for s=0,1,2."""
    col = []
    for s in range(3):
        idx = s + 2
        val = 0
        for j in range(idx + 1):
            term = math.comb(c, idx - j) * math.comb(d, j) * pow(eps, j, p)
            val = (val + term) % p
        col.append(val)
    return col


def verify_integer_identity():
    """Verify exact integer determinant formula for original unnormalized binomial columns."""
    checks = 0
    for r in range(1, 7):
        w = 2 * r
        for c in (w, w + 1, w + 2, w + 5):
            for d in (w, w + 1, w + 3):
                for m in (-7, -3, -1, 1, 2, 3, 5, 11):
                    col_b = orig_col_int(c, d, m)
                    col_c = orig_col_int(c - w, d, m)
                    col_d = orig_col_int(c, d - w, m)
                    got = det3_cols(col_b, col_c, col_d)
                    exp = 2 * r * r * (2 * r + 1) * (m - 1) * (m ** (3 * d - w - 2))
                    require(got == exp, f"int det mismatch r={r} c={c} d={d} m={m}: {got} != {exp}")
                    checks += 1
    return checks


def analyze_multiplicative_group(p_max):
    """Analyze <2, 3> <= (Z/pZ)* for all primes 5 <= p <= p_max."""
    primes = [p for p in sieve_primes(p_max) if p >= 5]
    neg1_in_h = 0
    neg1_not_in_h = 0
    ord2_even_only = 0
    ord3_even_only = 0
    both_even = 0
    both_odd = 0
    excluded_primes_sample = []
    excluded_count_below_1000 = 0
    excluded_count_below_10000 = 0

    prime_records = []
    for p in primes:
        tfac = prime_factors_distinct(p - 1)
        ord2 = multiplicative_order(2, p, tfac)
        ord3 = multiplicative_order(3, p, tfac)
        sub_order = math.lcm(ord2, ord3)
        e2 = (ord2 % 2) == 0
        e3 = (ord3 % 2) == 0
        # Exact witness verification that -1 in <2,3> iff ord2 even or ord3 even.
        has_neg1 = e2 or e3
        if e2:
            require(pow(2, ord2 // 2, p) == p - 1, f"ord2 half-power not -1 mod {p}")
        if e3:
            require(pow(3, ord3 // 2, p) == p - 1, f"ord3 half-power not -1 mod {p}")
        if not has_neg1:
            require(sub_order % 2 == 1, f"sub_order even without -1 mod {p}")

        if has_neg1:
            neg1_in_h += 1
        else:
            neg1_not_in_h += 1
            if p < 1000:
                excluded_count_below_1000 += 1
            if p <= 10000:
                excluded_count_below_10000 += 1
            if len(excluded_primes_sample) < 30:
                excluded_primes_sample.append(
                    {"p": p, "ord2": ord2, "ord3": ord3, "subgroup_order": sub_order}
                )

        if e2 and e3:
            both_even += 1
        elif e2 and not e3:
            ord2_even_only += 1
        elif e3 and not e2:
            ord3_even_only += 1
        else:
            both_odd += 1

        prime_records.append((p, ord2, ord3, sub_order, has_neg1))

    # Breakdown for fixed r = 1..5 over all primes 5 <= p <= p_max.
    r_breakdown = {}
    for r in range(1, 6):
        char_bad_primes = [p for p, *_ in prime_records if (r * (2 * r + 1)) % p == 0]
        char_bad_set = set(char_bad_primes)
        char_only = 0
        slope_only_realizable = 0
        both_char_and_slope = 0
        unconditionally_safe = 0
        for p, _o2, _o3, _so, has_neg1 in prime_records:
            cbad = p in char_bad_set
            if cbad and has_neg1:
                both_char_and_slope += 1
            elif cbad and not has_neg1:
                char_only += 1
            elif not cbad and has_neg1:
                slope_only_realizable += 1
            else:
                unconditionally_safe += 1
        r_breakdown[f"r={r}"] = {
            "w": 2 * r,
            "characteristic_bad_primes_ge5": char_bad_primes,
            "characteristic_only_count": char_only,
            "slope_only_realizable_count": slope_only_realizable,
            "both_char_and_slope_count": both_char_and_slope,
            "unconditionally_safe_all_ab_count": unconditionally_safe,
            "total_primes": len(prime_records),
        }

    return primes, prime_records, {
        "p_min": 5,
        "p_max": p_max,
        "total_primes_tested": len(primes),
        "eps_zero_realizable_count": 0,
        "neg1_in_subgroup_2_3_count": neg1_in_h,
        "neg1_not_in_subgroup_2_3_count": neg1_not_in_h,
        "parity_breakdown": {
            "ord2_even_and_ord3_even": both_even,
            "ord2_even_and_ord3_odd": ord2_even_only,
            "ord2_odd_and_ord3_even": ord3_even_only,
            "ord2_odd_and_ord3_odd_unconditionally_safe": both_odd,
        },
        "excluded_count_p_lt_1000": excluded_count_below_1000,
        "excluded_count_p_le_10000": excluded_count_below_10000,
        "first_30_unconditionally_safe_primes": excluded_primes_sample,
        "fixed_r_classification": r_breakdown,
    }


def scan_balanced_families(primes, k_max=20):
    """
    Scan concrete balanced H3 families for all primes 5 <= p <= 10,000:
      - even balanced: (a, b, c, d) = (3, 4k-1, 2k, 2k)
      - odd balanced:  (a, b, c, d) = (3, 4k+1, 2k+1, 2k+1)
    under the multiplicative specialization eps == -2^a * 3^b (mod p),
    equivalently m == -2^{-a} * 3^{-b} (mod p).
    """
    families = []
    for k in range(2, k_max + 1):
        families.append(("even_balanced", k, 3, 4 * k - 1, 2 * k, 2 * k))
        families.append(("odd_balanced", k, 3, 4 * k + 1, 2 * k + 1, 2 * k + 1))

    total_family_prime_pairs = 0
    r1_matrix_checks = 0
    r1_rank_drops = 0
    r1_char_only_drops = 0
    r1_slope_only_drops = 0
    r1_both_drops = 0
    r1_slope_hits = []
    r1_cramer_num_zero_nondeg = 0
    r1_cramer_num_zero_samples = []

    all_r_char_drops = 0
    all_r_slope_drops = 0
    all_r_any_drops = 0
    all_r_total_triples = 0

    for fam_name, k, a, b, c, d in families:
        two_a = 1 << a
        three_b = 3 ** b
        slope_poly = two_a * three_b + 1  # eps == 1 (mod p) iff p | (2^a * 3^b + 1)

        for p in primes:
            total_family_prime_pairs += 1
            eps = (-pow(2, a, p) * pow(3, b, p)) % p
            m = (-pow(2, -a, p) * pow(3, -b, p)) % p
            require((m * eps) % p == 1, f"m*eps != 1 mod {p}")
            require(eps != 0, f"eps == 0 mod {p}")

            slope_bad = (eps == 1)
            require(slope_bad == (slope_poly % p == 0), f"slope_bad mismatch {fam_name} k={k} p={p}")

            # Direct r = 1 matrix check using BOTH unnormalized original columns and normalized F(c,d).
            col_b_orig = orig_col_mod(c, d, m, p)
            col_c_orig = orig_col_mod(c - 2, d, m, p)
            col_d_orig = orig_col_mod(c, d - 2, m, p)
            det_orig = det3_cols_mod(col_b_orig, col_c_orig, col_d_orig, p)

            col_b_norm = norm_col_mod(c, d, eps, p)
            col_c_norm = norm_col_mod(c - 2, d, eps, p)
            col_d_norm = norm_col_mod(c, d - 2, eps, p)
            det_norm = det3_cols_mod(col_b_norm, col_c_norm, col_d_norm, p)

            expected_norm = (6 * eps * (1 - eps)) % p
            require(det_norm == expected_norm, f"norm det mismatch p={p} k={k}")
            # Scale relation: det_orig == m^(3d-2) * det_norm (mod p) for r=1
            scale = pow(m, 3 * d - 2, p)
            require(det_orig == (scale * det_norm) % p, f"orig-norm scale mismatch p={p} k={k}")

            char_bad_r1 = (3 % p == 0)  # p >= 5, so 2*1*3 % p != 0 always!
            require((det_norm == 0) == (char_bad_r1 or slope_bad), f"rank-drop criterion mismatch p={p} k={k}")
            r1_matrix_checks += 1

            if det_norm == 0:
                r1_rank_drops += 1
                if char_bad_r1 and slope_bad:
                    r1_both_drops += 1
                elif char_bad_r1:
                    r1_char_only_drops += 1
                else:
                    r1_slope_only_drops += 1
                    r1_slope_hits.append(
                        {
                            "family": fam_name,
                            "k": k,
                            "a": a,
                            "b": b,
                            "c": c,
                            "d": d,
                            "p": p,
                            "m_mod_p": m,
                            "eps_mod_p": eps,
                        }
                    )
            else:
                # Non-degenerate r=1: check if Cramer numerator N_1 = det[B, C, -A] vanishes mod p.
                col_a_norm = norm_a_col_mod(c, d, eps, p)
                neg_a = [(-x) % p for x in col_a_norm]
                numer = det3_cols_mod(col_b_norm, col_c_norm, neg_a, p)
                if numer == 0:
                    r1_cramer_num_zero_nondeg += 1
                    if len(r1_cramer_num_zero_samples) < 20:
                        r1_cramer_num_zero_samples.append(
                            {
                                "family": fam_name,
                                "k": k,
                                "a": a,
                                "b": b,
                                "p": p,
                                "eps_mod_p": eps,
                            }
                        )

            # Check full range r = 1..k for exact determinant criterion.
            for r in range(1, k + 1):
                all_r_total_triples += 1
                cbad = ((r * (2 * r + 1)) % p == 0)
                if cbad:
                    all_r_char_drops += 1
                if slope_bad:
                    all_r_slope_drops += 1
                if cbad or slope_bad:
                    all_r_any_drops += 1

    # Also find ALL primes p in [5, 10000] realizing 2^3 * 3^b == -1 (mod p) for odd b in [7, 41].
    # Notice: for (a,b) in {(3,4k-1), (3,4k+1)}, k=2..10, the pairs are distinct odd b in [7, 41].
    slope_hits_by_p = sorted({hit["p"] for hit in r1_slope_hits})

    return {
        "k_range": [2, k_max],
        "num_family_instances": len(families),
        "total_family_prime_pairs": total_family_prime_pairs,
        "r1_direct_matrix_checks": r1_matrix_checks,
        "r1_total_rank_drops": r1_rank_drops,
        "r1_char_only_drops": r1_char_only_drops,
        "r1_slope_only_drops": r1_slope_only_drops,
        "r1_both_drops": r1_both_drops,
        "r1_slope_hit_primes": slope_hits_by_p,
        "r1_slope_hit_count": len(r1_slope_hits),
        "r1_slope_hits": r1_slope_hits,
        "r1_cramer_numerator_zero_when_invertible_count": r1_cramer_num_zero_nondeg,
        "r1_cramer_numerator_zero_samples": r1_cramer_num_zero_samples,
        "all_r_1_to_k_total_triples": all_r_total_triples,
        "all_r_1_to_k_char_bad_triples": all_r_char_drops,
        "all_r_1_to_k_slope_bad_triples": all_r_slope_drops,
        "all_r_1_to_k_any_rank_drop_triples": all_r_any_drops,
    }


def main():
    parser = argparse.ArgumentParser(
        description="H3 Algebra-to-Actual-Prime Transfer verification (primes 5 <= p <= 10,000)."
    )
    parser.add_argument(
        "--p-max",
        type=int,
        default=10000,
        help="Upper bound for primes p >= 5 (default: 10000).",
    )
    parser.add_argument(
        "--k-max",
        type=int,
        default=20,
        help="Maximum balanced-family parameter k >= 2 (default: 20).",
    )
    parser.add_argument(
        "--out",
        type=str,
        default=None,
        help="Optional output JSON path. Writes to stdout if omitted.",
    )
    args = parser.parse_args()

    require(args.p_max >= 5, "--p-max must be >= 5")
    require(args.k_max >= 2, "--k-max must be >= 2")

    int_checks = verify_integer_identity()
    primes, _prime_records, group_summary = analyze_multiplicative_group(args.p_max)
    family_summary = scan_balanced_families(primes, k_max=args.k_max)

    report = {
        "status": "PASS",
        "optimization_flag_check": "optimized" if not __debug__ else "standard",
        "scope": (
            "Exact algebra-to-actual-prime transfer theorem for the normalized 3x3 H3 binomial matrix "
            "D(r, eps) = 2*r^2*(2*r+1)*eps*(1-eps) across all primes 5 <= p <= p_max under real "
            "multiplicative parameters eps == -2^a * 3^b (mod p). Does NOT close general Issue #4 "
            "or Erdos Problem #203."
        ),
        "exact_transfer_theorem": {
            "unnormalized_identity": "det[B, C, D] = 2 * r^2 * (2*r + 1) * (m - 1) * m^(3*d - 2*r - 2)",
            "normalized_identity": "D(r, eps) = 2 * r^2 * (2*r + 1) * eps * (1 - eps), eps = m^(-1)",
            "integer_identity_checks": int_checks,
            "bad_prime_set_fixed_r_and_fixed_ab": (
                "S_bad(r, a, b) = {p : p | 2*r*(2*r+1)} U {p : p | (2^a * 3^b + 1)}"
            ),
            "bad_prime_set_fixed_r_any_ab": (
                "For p >= 5: eps == 0 (mod p) is NEVER realized. "
                "eps == 1 (mod p) is realizable in -<2,3> mod p iff -1 in <2,3> mod p "
                "iff (ord_p(2) is even OR ord_p(3) is even)."
            ),
            "necessary_and_sufficient_rank_drop_mod_p": (
                "For p >= 5 and m == -2^(-a)*3^(-b) (mod p): "
                "det[B, C, D] == 0 (mod p) <=> p | r*(2*r+1) OR p | (2^a * 3^b + 1)."
            ),
        },
        "multiplicative_group_analysis": group_summary,
        "balanced_family_scan": family_summary,
        "proved_vs_open": {
            "unconditionally_proved": [
                "For any fixed r >= 1 and fixed (a, b), the rank-drop locus of the 3x3 binomial minor "
                "M(r, eps) is contained in the FINITE set S_bad(r, a, b) = {p | 2*r*(2*r+1)} U {p | 2^a*3^b + 1}.",
                "For all primes p >= 5, eps = -2^a*3^b (mod p) is never 0 (mod p), eliminating the eps=0 pole unconditionally.",
                "For all primes p >= 5 with BOTH ord_p(2) and ord_p(3) odd, -1 is NOT in <2,3> mod p, so "
                "eps == 1 (mod p) is unconditionally impossible for ALL integers (a, b) simultaneously.",
                "For r = 1 specifically, 2*r*(2*r+1) = 6 has NO prime factors >= 5, so EVERY r = 1 rank drop "
                "at p >= 5 is strictly a slope-degeneracy hit p | (2^a*3^b + 1).",
                "For any fixed row/minor system whose 48-row minor ideal has nonzero resultant R(m) in Z[m], "
                "only finitely many primes divide the leading coefficient or R(m_0) for fixed rational m_0."
            ],
            "remains_open_for_general_issue4": [
                "Uniformity over unbounded r: the union over all r >= 1 of {p : p | 2*r*(2*r+1)} covers ALL primes.",
                "Uniformity over unbounded (a, b): when eps == -2^a*3^b (mod p) varies with p, the set "
                "{p : p | 2^a*3^b + 1 for some (a,b)} includes every prime with even ord_p(2) or even ord_p(3).",
                "Higher-order specialization primes dividing the full 48-row minor ideal resultant (beyond the "
                "single 3x3 leading determinant) and singular-branch elimination at m == 1 (mod p).",
                "Cramer numerator zeros N_1(c, d, eps) == 0 (mod p) at invertible primes do not drop matrix rank "
                "but change the valuation of solved coordinates (b_r, c_r, d_r), affecting the all-k induction step.",
                "Characteristic 2 requires separate treatment outside the half-polynomial binomial formula."
            ],
        },
    }

    payload = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(payload)
    else:
        sys.stdout.write(payload)


if __name__ == "__main__":
    main()
