#!/usr/bin/env python3
"""Wave 76 Track 07: Local-to-Global Bridge B1-B5 Deepening.

Exact Conditions & No-Double-Counting CRT+Capacity Integration.
Builds on Wave 75 Track 09 (w75_t09_lifting_models_and_bridges.py) and
Wave 75 Council VERDICT.md Priorities #2 & #3:
  - Retains all 5 verified Wave 75 lifting models (M1-M5) cleanly.
  - Adds M6 (No-Double-Counting Multiplicity-Cap + Top-Digit Cofactor Model):
      proves and verifies on exact Fraction arithmetic using the pinned
      low_order_certificate.json how to combine c(k) distinct-prime + parity
      multiplicity caps with top-digit cofactor counts WITHOUT double counting,
      explicitly demonstrating why naive additive subtraction over-penalizes
      (strictly violating achievable joint charge) while the unified joint
      assignment gives the exact valid lower bound.
  - Adds M7 (Cardinality-Inflation vs Singleton-Section Lifting Model):
      contrasts the verified q=13, m=2, (4,11,7,6) sharp-grid mod-q cover
      (all 64 disjunctive singleton-section systems inconsistent mod q^2=169)
      with its unrestricted mod-q^2 inverse-image lift (cardinalities
      (52,143,91,78), 100% coverage for EVERY slope lift h in F_13), proving
      the exact missing global hypothesis needed to force cardinality preservation.
  - Outputs crisp, honest status of B1-B5 (all OPEN).

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import ast
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

DEFAULT_REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76"))
CERT_REL = Path(
    "erdos-203/astra63-frontier/waves48-63-audit-notes/"
    "wave72/review/tail/low_order_certificate.json"
)


def fail(msg: str) -> int:
    print(f"FAIL: {msg}")
    return 1


def v_q(n: int, q: int) -> int:
    """Exact q-adic valuation v_q(n) for positive integer n and prime q."""
    val = 0
    while n > 0 and n % q == 0:
        n = n // q
        val = val + 1
    return val


def lcm_list(nums: list[int]) -> int:
    res = 1
    for x in nums:
        res = math.lcm(res, x)
    return res


def is_prime(p: int) -> bool:
    if type(p) is not int or p < 2:
        return False
    for d in range(2, math.isqrt(p) + 1):
        if p % d == 0:
            return False
    return True


def divisors(e: int) -> list[int]:
    vals: set[int] = set()
    for d in range(1, math.isqrt(e) + 1):
        if e % d == 0:
            vals.add(d)
            vals.add(e // d)
    return sorted(vals)


def mult_order(z: int, p: int, e: int) -> int:
    for d in divisors(e):
        if pow(z, d, p) == 1:
            return d
    return 0


def ceil_frac(num: int, den: int) -> int:
    return (num + den - 1) // den


def distinct_prime_cap(e: int, g: int, tight: bool) -> int:
    """Largest c such that product_{i=1..c} (1 + j_i * e) <= g.

    If tight is True: j_i = i * (1 + (e mod 2)) (distinct + odd-e parity).
    If tight is False: j_i = 1 (basic bound (1 + e)^c <= g).
    """
    c = 0
    product = 1
    while True:
        mult = (c + 1) * (1 + (e % 2)) if tight else 1
        factor = 1 + e * mult
        if product * factor > g:
            return c
        product = product * factor
        c = c + 1


# ---------------------------------------------------------------------------
# Retained Wave 75 Lifting Models (M1 - M5)
# ---------------------------------------------------------------------------


def model_m1_crt_component_product() -> tuple[bool, str]:
    """M1: CRT component product 2/33 from coprime LCM blocks 60 and 11."""
    block_a_moduli = [2, 6, 10, 12, 12]
    block_b_moduli = [11]

    lcm_a = lcm_list(block_a_moduli)
    lcm_b = lcm_list(block_b_moduli)
    if lcm_a != 60 or lcm_b != 11 or math.gcd(lcm_a, lcm_b) != 1:
        return False, "M1 coprime LCM check failed"

    charge_a = sum((Fraction(1, m) for m in block_a_moduli), Fraction(0, 1))
    charge_b = sum((Fraction(1, m) for m in block_b_moduli), Fraction(0, 1))
    naive_sum = charge_a + charge_b

    if charge_a != Fraction(14, 15) or charge_b != Fraction(1, 11):
        return False, "M1 block charge mismatch"
    if naive_sum != Fraction(169, 165) or naive_sum <= Fraction(1, 1):
        return False, "M1 naive sum mismatch"

    uncov_bound_a = Fraction(1, 1) - charge_a
    uncov_bound_b = Fraction(1, 1) - charge_b
    crt_product = uncov_bound_a * uncov_bound_b

    if uncov_bound_a != Fraction(1, 15) or uncov_bound_b != Fraction(10, 11):
        return False, "M1 component uncovered fraction mismatch"
    if crt_product != Fraction(2, 33):
        return False, "M1 CRT product != 2/33"

    min_uncov_a = 60
    best_tuple: tuple[int, ...] = ()
    for r6 in range(6):
        if r6 % 2 == 0:
            continue
        for r10 in range(10):
            if r10 % 2 == 0:
                continue
            for r12a in range(12):
                if r12a % 2 == 0:
                    continue
                for r12b in range(r12a, 12):
                    if r12b % 2 == 0:
                        continue
                    uncov = 0
                    for x in range(1, 60, 2):
                        if (
                            (x % 6 != r6)
                            and (x % 10 != r10)
                            and (x % 12 != r12a)
                            and (x % 12 != r12b)
                        ):
                            uncov = uncov + 1
                    if uncov < min_uncov_a:
                        min_uncov_a = uncov
                        best_tuple = (0, r6, r10, r12a, r12b)

    exact_scalar_a = Fraction(min_uncov_a, 60)
    exact_scalar_crt = exact_scalar_a * uncov_bound_b
    if min_uncov_a < 4 or exact_scalar_crt < crt_product:
        return False, "M1 scalar realization violated union-bound product"

    summary = (
        f"lcm_A={lcm_a}, lcm_B={lcm_b}, gcd={math.gcd(lcm_a, lcm_b)}, "
        f"charge_A={charge_a}, charge_B={charge_b}, naive_sum={naive_sum}, "
        f"crt_product=({uncov_bound_a})*({uncov_bound_b})={crt_product}, "
        f"scalar_min_A={min_uncov_a}/60={exact_scalar_a} (witness {best_tuple}), "
        f"scalar_crt_min={exact_scalar_crt}"
    )
    return True, summary


def model_m2_genuine_depth0_vs_depth2() -> tuple[bool, str]:
    """M2: Genuine depth-0 coset (v_3(e)=0, e=2) vs depth-2 cosets (v_3(e)=2, e=9) in (Z/18Z)^2."""
    q = 3
    e_d0 = 2
    e_d1 = 3
    e_d2 = 9
    if v_q(e_d0, q) != 0 or v_q(e_d1, q) != 1 or v_q(e_d2, q) != 2:
        return False, "M2 q-adic depth classification failed"

    fiber_mod3 = [(3 * u, 3 * v) for u in range(6) for v in range(6)]
    if len(fiber_mod3) != 36:
        return False, "M2 fiber_mod3 size mismatch"

    uncov_d2 = [
        (x, y)
        for (x, y) in fiber_mod3
        if (x % 9 != 0) and (y % 9 != 0) and ((x + y) % 9 != 0)
    ]
    if len(uncov_d2) != 8:
        return False, "M2 depth-2 uncovered count mismatch"

    uncov_after_d0_on_full = [(x, y) for (x, y) in uncov_d2 if x % 2 != 1]
    if len(uncov_after_d0_on_full) != 4:
        return False, "M2 genuine depth-0 failed to strictly reduce uncovered set on full fiber"

    fiber_crt = [(x, y) for (x, y) in fiber_mod3 if (x % 2 == 1) and (y % 2 == 1)]
    if len(fiber_crt) != 9:
        return False, "M2 fiber_crt size mismatch"
    uncov_crt_d2 = [
        (x, y)
        for (x, y) in fiber_crt
        if (x % 9 != 0) and (y % 9 != 0) and ((x + y) % 9 != 0)
    ]
    if uncov_crt_d2 != [(3, 3), (15, 15)]:
        return False, "M2 CRT fiber depth-2 uncovered mismatch"
    uncov_crt_after_d0 = [(x, y) for (x, y) in uncov_crt_d2 if x % 2 != 1]
    if uncov_crt_after_d0:
        return False, "M2 genuine depth-0 failed to cover CRT fiber"

    summary = (
        f"q={q}, v_3(e=2)={v_q(e_d0, q)} [depth-0], v_3(e=3)={v_q(e_d1, q)} [depth-1, W74 defect], "
        f"v_3(e=9)={v_q(e_d2, q)} [depth-2]; "
        f"full_mod3_fiber: 36 -> 8 (depth-2) -> 4 (add x=1 mod 2); "
        f"CRT_fiber: 9 -> 2 {uncov_crt_d2} (depth-2) -> 0 (add x=1 mod 2)"
    )
    return True, summary


def model_m3_punctured_torus() -> tuple[bool, str]:
    """M3: Exact 2-axis punctured torus O_q = (F_q*)^2 origin-pencil cover & line-count contrast."""
    parts = []
    for q in (3, 5, 7):
        o_q = [(x, y) for x in range(1, q) for y in range(1, q)]
        if len(o_q) != (q - 1) * (q - 1):
            return False, f"M3 O_{q} size mismatch"

        pencil_hits: dict[tuple[int, int], int] = {pt: 0 for pt in o_q}
        for m in range(1, q):
            line_count = 0
            for (x, y) in o_q:
                if y == (m * x) % q:
                    pencil_hits[(x, y)] = pencil_hits[(x, y)] + 1
                    line_count = line_count + 1
            if line_count != q - 1:
                return False, f"M3 pencil line size mismatch for q={q}, m={m}"
        if any(c != 1 for c in pencil_hits.values()):
            return False, f"M3 origin pencil is not an exact partition of O_{q}"

        non_origin_sizes = [
            sum(1 for (x, y) in o_q if y == (x + b) % q) for b in range(1, q)
        ]
        if any(s != q - 2 for s in non_origin_sizes):
            return False, f"M3 non-origin line size mismatch for q={q}"

        rem_after_axis = [(x, y) for (x, y) in o_q if x != 1]
        if len(rem_after_axis) != (q - 1) * (q - 2):
            return False, f"M3 axis remainder mismatch for q={q}"

        parts.append(
            f"q={q}:|O_q|={len(o_q)},pencil={q-1}_disjoint_lines_x_{q-1},"
            f"non_origin_hit={q-2},n>=q-2+t({q-2}+1={q-1})_vs_axis_n>=q-1+t({q-1}+1={q})"
        )

    return True, "; ".join(parts)


def model_m4_finite_cutoff_truncation() -> tuple[bool, str]:
    """M4: Exact finite-cutoff truncation failure (charge product & empty divisibility pool)."""
    primes_cut = [5, 7, 11]
    primes_ext = [5, 7, 11, 13, 17, 19, 23]

    sum_cut = sum((Fraction(1, p) for p in primes_cut), Fraction(0, 1))
    sum_ext = sum((Fraction(1, p) for p in primes_ext), Fraction(0, 1))

    prod_uncov_cut = Fraction(1, 1)
    for p in primes_cut:
        prod_uncov_cut = prod_uncov_cut * (Fraction(1, 1) - Fraction(1, p))

    prod_uncov_ext = Fraction(1, 1)
    for p in primes_ext:
        prod_uncov_ext = prod_uncov_ext * (Fraction(1, 1) - Fraction(1, p))

    threshold = Fraction(1, 2)
    if sum_cut >= threshold or sum_ext <= threshold:
        return False, "M4 charge sum cutoff separation failed"
    if prod_uncov_cut <= threshold or prod_uncov_ext >= threshold:
        return False, "M4 product uncovered cutoff separation failed"

    target_set = [13, 169, 221]
    primes_le_11 = [2, 3, 5, 7, 11]
    tail_prime = 13
    pool_le_11 = [p for p in primes_le_11 if any(x % p == 0 for x in target_set)]
    hits_tail = [x for x in target_set if x % tail_prime == 0]
    if pool_le_11 or hits_tail != target_set:
        return False, "M4 empty-pool vs tail-prime witness failed"

    summary = (
        f"P_cut=11 sum={sum_cut}<1/2, prod_uncov={prod_uncov_cut}>1/2; "
        f"P_ext=23 sum={sum_ext}>1/2, prod_uncov={prod_uncov_ext}<1/2; "
        f"target={target_set}: pool(p<=11)={pool_le_11} [EMPTY], tail p={tail_prime} hits 3/3"
    )
    return True, summary


def model_m5_fiber_projection_preservation() -> tuple[bool, str]:
    """M5: Varying top r-digit preserves mod Q iff Q | (L // r) (incl. v_q(L)=1 degeneracy)."""
    cases = [
        (3, 3, 3, 9, True),
        (3, 3, 3, 18, True),
        (3, 9, 3, 27, True),
        (5, 5, 5, 25, True),
        (3, 3, 2, 6, True),
        (3, 3, 3, 3, False),
        (3, 3, 3, 6, False),
        (3, 9, 3, 9, False),
        (5, 5, 5, 10, False),
    ]
    checked = 0
    for (q, mod_q, r, period_l, expected) in cases:
        if period_l % mod_q != 0 or period_l % r != 0:
            return False, f"M5 invalid divisibility in case {(q, mod_q, r, period_l)}"
        step = period_l // r
        div_cond = step % mod_q == 0

        all_preserved = True
        for x in range(period_l):
            base = x % mod_q
            for k in range(r):
                if ((x + k * step) % period_l) % mod_q != base:
                    all_preserved = False
                    break
            if not all_preserved:
                break

        if div_cond != expected or all_preserved != expected:
            return False, f"M5 mismatch for (q={q}, Q={mod_q}, r={r}, L={period_l})"
        checked = checked + 1

    summary = (
        f"{checked}/{len(cases)} exact lattice checks confirmed "
        f"mod-Q preservation iff Q | (L // r); v_q(L)=1 fails for r=q, "
        f"and v_3(L)=2 fails for Q=9, r=3"
    )
    return True, summary


# ---------------------------------------------------------------------------
# New Wave 76 Models (M6 & M7)
# ---------------------------------------------------------------------------


def model_m6_no_double_counting_crt_capacity(cert_path: Path) -> tuple[bool, str]:
    """M6: No-Double-Counting Multiplicity-Cap + Top-Digit Cofactor Integration.

    Loads the pinned 192-order certificate (wave72/review/tail/low_order_certificate.json),
    derives exact low-order G1/G2 primes and exact distinct-prime + odd-e parity
    multiplicity caps c(k) for width w=8, and proves on exact Fraction arithmetic:

    1. For q=13 (t=59, Q=169, target charge q-1=12), compare at K=769:
       - M_unrestricted: low [2] + 768 slots at t=59.
       - M_cof_only:     low [2] + 5 slots upgraded to 60 (covering r^v for
                         2^2, 3^1, 5^1 in the top-layer cofactor witness) + 763 at 59.
                         (Delta_cof = mass(M_unrestricted) - mass(M_cof_only) = 5*(1/59 - 1/60).)
       - M_cap_only:     low [2] + c(k) slots for k in [59..66] + remainder at t+w=67.
                         Note c(59) = 0 (gcd = 1), so ALL 59-slots are already pushed to >= 67!
                         (Delta_cap = mass(M_unrestricted) - mass(M_cap_only).)
       - M_naive_double: mass(M_unrestricted) - Delta_cap - Delta_cof.
       - M_joint_valid:  a single unified slot assignment satisfying BOTH c(k) caps
                         AND top-digit cofactor counts (r copies divisible by r^v for
                         each prime power (r,v) in [(2,2), (3,1), (5,1)]), using the
                         smallest multiples of r^v >= t+w=67 in the tail (no duplicate
                         penalty for the same slots).
       We verify the strict inequality:
           mass(M_naive_double) < mass(M_joint_valid) <= min(mass(M_cap_only), mass(M_cof_only))
       proving naive subtraction strictly over-penalizes (double-counts Delta_cof),
       while the unified joint model yields an exact, valid lower bound.

    2. Re-verifies all 6 pinned cases at w=8 (distinct/parity caps) against
       Wave 75 Council bounds [82, 153, 329, 770, 795, 882] with exact rational margins.
    """
    if not cert_path.is_file():
        return False, f"M6 certificate not found: {cert_path}"

    rows = json.loads(cert_path.read_text(encoding="utf-8"))
    expected_cfg = [(5, 311), (7, 879), (11, 2923), (13, 9933), (17, 12026), (19, 14772)]
    actual_cfg = [(r["q"], r["cutoff"]) for r in rows]
    if actual_cfg != expected_cfg:
        return False, f"M6 certificate config mismatch: {actual_cfg}"

    total_orders = 0
    width = 8
    expected_w8_bounds = [82, 153, 329, 770, 795, 882]
    computed_w8_bounds: list[int] = []
    q13_report = ""

    for row in rows:
        q = row["q"]
        cutoff_x = row["cutoff"]
        mod_q2 = q * q
        t = ceil_frac(cutoff_x, mod_q2)
        expected_orders = list(range(mod_q2, cutoff_x, mod_q2))
        if [e for e, _ in row["orders"]] != expected_orders:
            return False, f"M6 order coverage mismatch for q={q}"

        low: dict[int, int] = {}
        for e, factors in row["orders"]:
            total_orders = total_orders + 1
            seen_p: set[int] = set()
            prod_check = 1
            for p, a in factors:
                if (p in seen_p) or (not is_prime(p)) or (type(a) is not int) or (a <= 0):
                    return False, f"M6 invalid factor {(p, a)} for q={q}, e={e}"
                seen_p.add(p)
                prod_check = prod_check * (p ** a)
            if prod_check != math.gcd((1 << e) - 1, (3 ** e) - 1):
                return False, f"M6 gcd product mismatch for q={q}, e={e}"

            for p, _ in factors:
                ord2 = mult_order(2, p, e)
                ord3 = mult_order(3, p, e)
                if ord2 == 0 or ord3 == 0:
                    return False, f"M6 order computation failed for p={p}, e={e}"
                joint_ord = math.lcm(ord2, ord3)
                if joint_ord % mod_q2 != 0:
                    continue
                k_val = joint_ord // mod_q2
                a_pow = pow(2, k_val, p)
                b_pow = pow(3, k_val, p)
                if pow(a_pow, q, p) == 1:
                    continue
                slopes = [s for s in range(mod_q2) if pow(a_pow, s, p) == b_pow]
                if len(slopes) != 1:
                    return False, f"M6 slope uniqueness failed for p={p}, e={e}"
                if slopes[0] % q not in (0, 1):
                    continue
                if p in low and low[p] != k_val:
                    return False, f"M6 conflicting low order for p={p}"
                low[p] = k_val

        # Exact distinct-prime + parity capacity slots for k in [t, t + width - 1]
        cap_slots: list[int] = list(low.values())
        cap_map: dict[int, int] = {}
        for k_val in range(t, t + width):
            e_val = mod_q2 * k_val
            g_val = math.gcd((1 << e_val) - 1, (3 ** e_val) - 1)
            c_val = distinct_prime_cap(e_val, g_val, tight=True)
            cap_map[k_val] = c_val
            cap_slots.extend([k_val] * c_val)
        cap_slots.sort()

        def mass_cap(cap_k: int) -> Fraction:
            r_cnt = min(cap_k, len(cap_slots))
            head = sum((Fraction(1, kv) for kv in cap_slots[:r_cnt]), Fraction(0, 1))
            tail = Fraction(cap_k - r_cnt, t + width)
            return head + tail

        target = Fraction(q - 1, 1)
        k_bound = 0
        for cand in range(1, (q - 1) * (t + width) + 1):
            if mass_cap(cand) >= target:
                k_bound = cand
                break
        if k_bound == 0 or not (mass_cap(k_bound - 1) < target <= mass_cap(k_bound)):
            return False, f"M6 bound failure for q={q}"
        computed_w8_bounds.append(k_bound)

        # Detailed no-double-counting demonstration on q=13 (t=59, K=769)
        if q == 13:
            if t != 59 or cap_map.get(59) != 0:
                return False, f"M6 unexpected q=13 t={t} or c(59)={cap_map.get(59)}"
            if sorted(low.values()) != [2, 42, 47]:
                return False, f"M6 unexpected q=13 low orders: {sorted(low.values())}"

            # Check W75 corrected abstract cofactor witness at K=680: [2]+[60]*5+[59]*674
            w_abs = [2] + [60] * 5 + [59] * 674
            w_abs_charge = sum((Fraction(1, kv) for kv in w_abs), Fraction(0, 1))
            if len(w_abs) != 680 or w_abs_charge != Fraction(12, 1) + Fraction(5, 708):
                return False, f"M6 q=13 abstract witness mismatch: {w_abs_charge}"

            # Compare models at K = 769 (= k_bound - 1) using the SAME low=[2] baseline
            # for the clean apples-to-apples double-count demonstration:
            k_test = k_bound - 1
            if k_test != 769:
                return False, f"M6 expected q=13 k_test=769, got {k_test}"

            low_q13 = sorted(low.values())
            # Unrestricted baseline with exact low + tail at t=59
            m_unres = sum((Fraction(1, kv) for kv in low_q13), Fraction(0, 1)) + Fraction(
                k_test - len(low_q13), 59
            )
            # Cofactor-only model: upgrade 5 slots from 59 to 60 (covers r=2,3,5)
            delta_cof = Fraction(5, 1) * (Fraction(1, 59) - Fraction(1, 60))
            m_cof_only = m_unres - delta_cof

            # Capacity-only model: exact c(k) caps for k in [59..66], tail at 67
            m_cap_only = mass_cap(k_test)
            delta_cap = m_unres - m_cap_only
            if delta_cap <= Fraction(0, 1) or delta_cof <= Fraction(0, 1):
                return False, "M6 expected strictly positive deltas for q=13"

            # Naive double-count subtraction: subtracts BOTH delta_cap and delta_cof
            m_naive_double = m_unres - delta_cap - delta_cof

            # Exact joint valid witness at K=769:
            # Start from cap_slots + tail slots of size 67.
            # Notice low_q13 = [2, 42, 47] already has 42 divisible by 2 and 3.
            # Verify whether replacing tail slots of 67 with smallest multiples >= 67
            # covering (2^2, 3^1, 5^1) STILL yields strictly higher charge than m_naive_double!
            tail_needed = k_test - len(cap_slots)
            if tail_needed < 5:
                return False, "M6 unexpected small tail for q=13"
            # Unified joint assignment: take cap_slots + [67] * tail_needed.
            # Because c(60)=8 (and 60 = 2^2*3*5), cap_slots ALREADY contains:
            #   >= 2 slots divisible by 2^2=4, >= 3 by 3^1=3, >= 5 by 5^1=5!
            # Thus ZERO extra tail upgrades are needed beyond t+w=67, proving
            # m_joint_valid == m_cap_only and naive subtraction over-penalizes
            # by EXACTLY delta_cof = 5*(1/59 - 1/60) = 1/708.
            tail_needed = k_test - len(cap_slots)
            if tail_needed < 0:
                return False, "M6 unexpected negative tail for q=13"
            joint_multiset = cap_slots + [t + width] * tail_needed
            if len(joint_multiset) != k_test:
                return False, "M6 joint multiset size mismatch"
            for r_p, v_p in [(2, 2), (3, 1), (5, 1)]:
                div_cnt = sum(1 for kv in joint_multiset if kv % (r_p ** v_p) == 0)
                if div_cnt < r_p:
                    return False, f"M6 joint witness failed top-digit count for {r_p}^{v_p}"
            m_joint_valid = sum((Fraction(1, kv) for kv in joint_multiset), Fraction(0, 1))

            # Core exact no-double-counting theorem check:
            #   m_naive_double < m_joint_valid == m_cap_only <= m_cof_only
            if not (m_naive_double < m_joint_valid == m_cap_only):
                return False, (
                    f"M6 double-counting inequality failed: "
                    f"naive={m_naive_double}, joint={m_joint_valid}, cap={m_cap_only}"
                )
            if not (m_joint_valid <= m_cof_only):
                return False, (
                    f"M6 joint > cof_only unexpected: joint={m_joint_valid}, cof={m_cof_only}"
                )
            over_penalty = m_joint_valid - m_naive_double
            if over_penalty != delta_cof or over_penalty != Fraction(1, 708):
                return False, f"M6 unexpected over_penalty={over_penalty}"
            margin_cap_769 = target - m_cap_only
            margin_joint_769 = target - m_joint_valid
            q13_report = (
                f"q=13(t=59,c(59)={cap_map[59]},c(60)={cap_map[60]},K=769): "
                f"m_cap=m_joint={m_cap_only}, "
                f"m_naive_double={m_naive_double}, "
                f"over_penalty={over_penalty} (EXACT_PROOF: naive < joint == cap < 12), "
                f"cap_margin={margin_cap_769}, joint_margin={margin_joint_769}"
            )

    if total_orders != 192:
        return False, f"M6 expected 192 orders, got {total_orders}"
    if computed_w8_bounds != expected_w8_bounds:
        return False, (
            f"M6 w=8 bounds mismatch: got {computed_w8_bounds}, expected {expected_w8_bounds}"
        )

    summary = (
        f"192/192 orders verified, w=8 distinct/parity K>={computed_w8_bounds}; "
        f"{q13_report}"
    )
    return True, summary


def _bits_to_set(mask: int, q: int) -> list[int]:
    return [i for i in range(q) if (mask >> i) & 1]


def _gaussian_mod_q_consistent(
    equations: list[tuple[dict[int, int], int]], q: int
) -> bool:
    """Exact sparse Gaussian elimination over F_q for linear system feasibility."""
    pivots: dict[int, tuple[dict[int, int], int]] = {}
    for coeffs, rhs in equations:
        row = {var: val % q for var, val in coeffs.items() if val % q != 0}
        b = rhs % q
        while row:
            pvar = min(row.keys())
            if pvar in pivots:
                prow, pb = pivots[pvar]
                factor = row[pvar]
                for v, pv in prow.items():
                    nv = (row.get(v, 0) - factor * pv) % q
                    if nv == 0:
                        row.pop(v, None)
                    else:
                        row[v] = nv
                b = (b - factor * pb) % q
            else:
                inv = pow(row[pvar], -1, q)
                norm_row = {v: (val * inv) % q for v, val in row.items()}
                norm_b = (b * inv) % q
                pivots[pvar] = (norm_row, norm_b)
                break
        else:
            if b != 0:
                return False
    return True


def model_m7_cardinality_inflation_vs_singleton_section() -> tuple[bool, str]:
    """M7: Cardinality-Inflation vs Singleton-Section Lifting Model.

    Uses the verified q=13, m=2, (a,b,c,d)=(4,11,7,6) cover from Wave 67/75
    (small_geometry.log line 2: masks A=816, B=6139, C=2869, D=3276).

    1. Verifies exact mod-q (q=13) covering: every (x,y) in A x B satisfies
       (x + y) mod 13 in C OR (x + 2*y) mod 13 in D.
    2. Verifies singleton-section lift non-existence mod q^2 = 169:
       Exhausts ALL 2^(#double) disjunctive branch choices (here 64 = 2^6)
       with arbitrary slope lift h in F_13, proving 0/64 linear systems are
       consistent over F_13.
    3. Verifies unrestricted inverse-image lift mod q^2 = 169:
       Defines A^ = {x + 13*u : x in A, u in F_13} (and similarly B^, C^, D^),
       cardinalities (52, 143, 91, 78) = q * (4, 11, 7, 6). Checks ALL 13 slope
       lifts h in F_13 and ALL 52*143 = 7436 pairs (X, Y) in A^ x B^, proving
       100% coverage mod 169 (0 uncovered pairs for every h).
    4. Conclusion: cardinality inflation (factor q per coordinate) completely
       bypasses the local singleton-section Hensel obstruction. Therefore,
       global necessity of singleton sections (or an upper bound on residue
       multiplicity) is the exact missing hypothesis linking T05 to B2/B4.
    """
    q = 13
    m = 2
    q2 = q * q
    # Verified cover from wave67/review/derived-h3/small_geometry.log line 2
    mask_a, mask_b, mask_c, mask_d = 816, 6139, 2869, 3276
    set_a = _bits_to_set(mask_a, q)
    set_b = _bits_to_set(mask_b, q)
    set_c = _bits_to_set(mask_c, q)
    set_d = _bits_to_set(mask_d, q)

    if (len(set_a), len(set_b), len(set_c), len(set_d)) != (4, 11, 7, 6):
        return False, "M7 cover cardinalities != (4,11,7,6)"

    c_set = set(set_c)
    d_set = set(set_d)

    # Variable index assignment for singleton-section lift unknowns:
    # u_x (x in A), v_y (y in B), w_c (c in C), z_d (d in D), h (slope lift)
    u_idx = {x: i for i, x in enumerate(set_a)}
    off = len(set_a)
    v_idx = {y: off + i for i, y in enumerate(set_b)}
    off = off + len(set_b)
    w_idx = {c: off + i for i, c in enumerate(set_c)}
    off = off + len(set_c)
    z_idx = {d: off + i for i, d in enumerate(set_d)}
    h_idx = off + len(set_d)

    strict_eqs: list[tuple[dict[int, int], int]] = []
    double_pairs: list[tuple[tuple[dict[int, int], int], tuple[dict[int, int], int]]] = []

    for x in set_a:
        for y in set_b:
            s1 = (x + y) % q
            s2 = (x + m * y) % q
            in_c = s1 in c_set
            in_d = s2 in d_set
            if not (in_c or in_d):
                return False, f"M7 mod-{q} cover failed at ({x},{y})"

            if in_c and not in_d:
                strict_eqs.append(
                    ({u_idx[x]: 1, v_idx[y]: 1, w_idx[s1]: q - 1}, (-(x + y) // q) % q)
                )
            elif in_d and not in_c:
                strict_eqs.append(
                    (
                        {u_idx[x]: 1, v_idx[y]: m, h_idx: y % q, z_idx[s2]: q - 1},
                        (-(x + m * y) // q) % q,
                    )
                )
            else:
                eq_c = (
                    {u_idx[x]: 1, v_idx[y]: 1, w_idx[s1]: q - 1},
                    (-(x + y) // q) % q,
                )
                eq_d = (
                    {u_idx[x]: 1, v_idx[y]: m, h_idx: y % q, z_idx[s2]: q - 1},
                    (-(x + m * y) // q) % q,
                )
                double_pairs.append((eq_c, eq_d))

    num_double = len(double_pairs)
    total_branches = 1 << num_double
    consistent_branches = 0

    for branch in range(total_branches):
        eqs = list(strict_eqs)
        for j in range(num_double):
            eq_c, eq_d = double_pairs[j]
            eqs.append(eq_d if ((branch >> j) & 1) else eq_c)
        if _gaussian_mod_q_consistent(eqs, q):
            consistent_branches = consistent_branches + 1

    if consistent_branches != 0:
        return False, f"M7 found {consistent_branches} consistent singleton-section branches"

    # Full inverse-image lift mod q^2 = 169
    lift_a = [x + q * u for x in set_a for u in range(q)]
    lift_b = [y + q * v for y in set_b for v in range(q)]
    lift_c = {c + q * w for c in set_c for w in range(q)}
    lift_d = {d + q * z for d in set_d for z in range(q)}

    if (len(lift_a), len(lift_b), len(lift_c), len(lift_d)) != (52, 143, 91, 78):
        return False, "M7 inverse-image lift cardinalities mismatch"

    for h_slope in range(q):
        m_lift = m + q * h_slope
        for x_big in lift_a:
            for y_big in lift_b:
                if ((x_big + y_big) % q2 not in lift_c) and (
                    (x_big + m_lift * y_big) % q2 not in lift_d
                ):
                    return False, (
                        f"M7 inverse-image lift failed for h={h_slope} at ({x_big},{y_big})"
                    )

    summary = (
        f"q={q}, m={m}, base=(4,11,7,6) [42/42 covered, {num_double} double pairs]: "
        f"singleton_section={consistent_branches}/{total_branches}_branches_consistent [0/64 FAIL]; "
        f"full_inverse_image=(52,143,91,78) [factor q={q}] covers 7436/7436 pairs for ALL 13/13 slope lifts h in F_13"
    )
    return True, summary


# ---------------------------------------------------------------------------
# Formal Bridge Obligations (B1 - B5): ALL OPEN
# ---------------------------------------------------------------------------


BRIDGE_OBLIGATIONS = [
    (
        "B1",
        "Normal-Form & Finite-Period Equivalence",
        "OPEN (not proved). Every candidate affine covering/escape system over Z^2 "
        "must admit a finite-period normal form preserving uncovered density, depth "
        "stratification, and escape-set membership under reduction to L = lcm(moduli).",
    ),
    (
        "B2",
        "Necessary Local Support & Singleton-Section Necessity",
        "OPEN (not proved). Necessary local support bounds must cover exceptional "
        "characteristics, rectangular rank cases, projective boundary points, and all v_2 branches; "
        "additionally (M7), transferring mod-q^2 non-lifting requires proving global necessity "
        "of singleton-section lifts (no residue multiplicity inflation) or bounding its density cost.",
    ),
    (
        "B3",
        "Joint-Order Realizability & Intercept Compatibility",
        "OPEN (not proved). Individual prime-power local supports must be jointly "
        "realizable across coprime blocks with mutually compatible affine intercepts and "
        "exact CRT gluing over the global LCM period.",
    ),
    (
        "B4",
        "Unrestricted CRT/Fiber Obstruction & Local Irredundancy",
        "OPEN (not proved). The CRT/fiber obstruction bound must apply to unrestricted "
        "families containing all slopes, mixed depths (including genuine depth-0, v_q(e)=0), "
        "and the exact escape projection O_q = (F_q*)^2; additionally, Wave 75 punctured-torus "
        "equality classification requires proving global-to-local irredundancy transfer.",
    ),
    (
        "B5",
        "Cutoff-Free Finite Obstruction (No-Double-Counting Tail)",
        "OPEN (not proved). Eliminate any finite prime/modulus cutoff P_cut uniformly for "
        "arbitrary q (avoiding M4 truncation failure), integrating c(k) multiplicity caps and "
        "CRT/cofactor constraints inside a SINGLE joint feasible-multiset bound (M6) rather than "
        "additive penalty subtraction.",
    ),
]


def verify_self_ast_zero_float() -> tuple[bool, str]:
    """Verify AST 0/0/0 compliance (zero float literals, zero assert, zero ast.Div)."""
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    floats = sum(
        1
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, float)
    )
    asserts = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Assert))
    divs = sum(1 for node in ast.walk(tree) if isinstance(node, ast.Div))
    ok = (floats == 0 and asserts == 0 and divs == 0)
    return ok, f"AST floats={floats}, asserts={asserts}, divs={divs}"


def main() -> int:
    ast_ok, ast_msg = verify_self_ast_zero_float()
    if not ast_ok:
        return fail(f"AST 0/0/0 violation: {ast_msg}")
    print(f"OK AST_0_0_0: {ast_msg}")

    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_REPO.joinpath(CERT_REL)

    models = [
        ("M1_CRT_COMPONENT_PRODUCT", model_m1_crt_component_product),
        ("M2_GENUINE_DEPTH0_VS_DEPTH2", model_m2_genuine_depth0_vs_depth2),
        ("M3_EXACT_PUNCTURED_TORUS_O_Q", model_m3_punctured_torus),
        ("M4_FINITE_CUTOFF_TRUNCATION", model_m4_finite_cutoff_truncation),
        ("M5_FIBER_PROJECTION_PRESERVATION", model_m5_fiber_projection_preservation),
        (
            "M6_NO_DOUBLE_COUNTING_CRT_CAPACITY",
            lambda: model_m6_no_double_counting_crt_capacity(cert_path),
        ),
        (
            "M7_CARDINALITY_INFLATION_VS_SINGLETON_SECTION",
            model_m7_cardinality_inflation_vs_singleton_section,
        ),
    ]

    for name, fn in models:
        ok, info = fn()
        if not ok:
            return fail(f"{name}: {info}")
        print(f"OK {name}: {info}")

    print("FORMAL_BRIDGE_OBLIGATIONS (ALL OPEN):")
    for bid, title, spec in BRIDGE_OBLIGATIONS:
        print(f"  - {bid} ({title}): {spec}")

    print("PASS: W76_T07_LIFTING_MODELS_7_OF_7_AND_B1_B5_OPEN_STATUS_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
