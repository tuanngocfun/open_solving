#!/usr/bin/env python3
"""Wave 77 Track 3: Repaired M6 cofactor constraints (7, 11, 47) & width-512 tail bounds.

Pure integer and exact Fraction arithmetic.
AST 0/0/0 clean: 0 float literals, 0 assert statements, 0 ast.Div nodes.
Honors ERDOS_REPO_DIR (default: /tmp/repo_w77).
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import time


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


@lru_cache(maxsize=None)
def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n == 2:
        return True
    if n % 2 == 0:
        return False
    limit = math.isqrt(n)
    d = 3
    while d <= limit:
        if n % d == 0:
            return False
        d = d + 2
    return True


@lru_cache(maxsize=None)
def prime_divisors(n: int) -> tuple[int, ...]:
    res: list[int] = []
    x = n
    if x % 2 == 0:
        res.append(2)
        while x % 2 == 0:
            x = x // 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            res.append(d)
            while x % d == 0:
                x = x // d
        d = d + 2
    if x > 1:
        res.append(x)
    return tuple(res)


def gcd_2_3(e: int) -> int:
    a = (1 << e) - 1
    return math.gcd(a, pow(3, e, a) - 1)


def primitive_part(e: int) -> int:
    g = gcd_2_3(e)
    for r in prime_divisors(e):
        if g == 1:
            break
        d = e // r
        common = math.gcd(g, math.gcd(pow(2, d, g) - 1, pow(3, d, g) - 1))
        while common > 1:
            g = g // common
            common = math.gcd(g, common)
    return g


def joint_order(p: int, e: int) -> int:
    j = e
    for r in prime_divisors(e):
        while j % r == 0 and pow(2, j // r, p) == 1 and pow(3, j // r, p) == 1:
            j = j // r
    return j


def parity_cap_unfiltered(e: int, g: int) -> int:
    """W76 M6 unfiltered odd-e parity cap: largest c with prod_{i=1..c} (1 + i*s*e) <= g."""
    s = 1 + (e % 2)
    c = 0
    prod_val = 1
    while True:
        factor = 1 + e * ((c + 1) * s)
        if prod_val * factor > g:
            return c
        prod_val = prod_val * factor
        c = c + 1


def prime_filtered_cap(e: int, g: int) -> int:
    """Exact prime-filtered capacity in 1 + lcm(e, 2)*j with bracket verification."""
    step = math.lcm(e, 2)
    j = 1
    c = 0
    prod_val = 1
    while prod_val * (1 + step * j) <= g:
        cand = 1 + step * j
        if is_prime(cand):
            prod_val = prod_val * cand
            c = c + 1
        j = j + 1
    require(prod_val <= g < prod_val * (1 + step * j), f"cap bracket failed for e={e}")
    return c


def maximal_cofactor_defects(multiset: list[int]) -> dict[int, tuple[int, int, int]]:
    """For every prime r dividing any k in multiset, require |{k: r^{V_r} | k}| >= r."""
    primes: set[int] = set()
    for k in multiset:
        for r in prime_divisors(k):
            primes.add(r)
    defects: dict[int, tuple[int, int, int]] = {}
    for r in sorted(primes):
        max_pow = 1
        while any(k % (max_pow * r) == 0 for k in multiset):
            max_pow = max_pow * r
        cnt = sum(1 for k in multiset if k % max_pow == 0)
        if cnt < r:
            defects[r] = (max_pow, cnt, r)
    return defects


def exact_mass(multiset: list[int]) -> Fraction:
    return sum((Fraction(1, k) for k in multiset), Fraction(0, 1))


def ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def smallest_multiple_at_least(base: int, m: int) -> int:
    return ceil_div(base, m) * m


def solve_m6_q13_w8(low_q13: list[int], t: int, width: int) -> dict[str, object]:
    """Repair M6 at q=13, w=8, K=769 with exact maximal cofactor counts for all primes."""
    require(t == 59 and width == 8, f"unexpected q=13 params t={t}, width={width}")
    require(low_q13 == [2, 42, 47], f"unexpected q=13 low orders: {low_q13}")
    mod_q2 = 169
    target = Fraction(12, 1)
    k_test = 769
    tail_k = t + width
    require(tail_k == 67, "expected tail_k=67")

    cap_map: dict[int, int] = {}
    cap_slots: list[int] = list(low_q13)
    for kv in range(t, t + width):
        ev = mod_q2 * kv
        gv = gcd_2_3(ev)
        cv = parity_cap_unfiltered(ev, gv)
        cap_map[kv] = cv
        cap_slots.extend([kv] * cv)
    cap_slots.sort()
    require(cap_map == {59: 0, 60: 8, 61: 0, 62: 0, 63: 0, 64: 2, 65: 0, 66: 3},
            f"unexpected W76 parity cap map: {cap_map}")
    require(len(cap_slots) == 16, f"expected 16 cap slots, got {len(cap_slots)}")

    # 1. Old W76 relaxed witness (expected to fail 7, 11, 47)
    old_tail_cnt = k_test - len(cap_slots)
    old_ks = cap_slots + [tail_k] * old_tail_cnt
    old_mass = exact_mass(old_ks)
    old_margin = target - old_mass
    old_defects = maximal_cofactor_defects(old_ks)
    require(old_mass == Fraction(465312669, 38795680), f"old M6 mass mismatch: {old_mass}")
    require(old_margin == Fraction(235491, 38795680), f"old M6 margin mismatch: {old_margin}")
    require(set(old_defects.keys()) == {7, 11, 47}, f"unexpected old defects: {old_defects}")
    require(old_defects[7] == (7, 1, 7)
            and old_defects[11] == (11, 3, 11)
            and old_defects[47] == (47, 1, 47),
            f"defect tuple mismatch: {old_defects}")

    delta_cof_old = Fraction(5, 1) * (Fraction(1, 59) - Fraction(1, 60))
    require(delta_cof_old == Fraction(1, 708), "unexpected delta_cof_old")
    m_naive_double = old_mass - delta_cof_old

    # 2. Forced-keep all cap_slots, merged optimal tail upgrades (8*77 + 46*94 + 699*67)
    keep_merged_ks = cap_slots + [77] * 8 + [94] * 46 + [tail_k] * (old_tail_cnt - 8 - 46)
    require(len(keep_merged_ks) == k_test, "keep_merged length mismatch")
    require(maximal_cofactor_defects(keep_merged_ks) == {}, "keep_merged has cofactor defects")
    keep_merged_mass = exact_mass(keep_merged_ks)
    keep_merged_margin = target - keep_merged_mass

    # 3. Forced-keep all cap_slots, unmerged upgrades (6*70 + 8*88 + 46*94 + 693*67)
    keep_unmerged_ks = cap_slots + [70] * 6 + [88] * 8 + [94] * 46 + [tail_k] * (old_tail_cnt - 6 - 8 - 46)
    require(len(keep_unmerged_ks) == k_test, "keep_unmerged length mismatch")
    require(maximal_cofactor_defects(keep_unmerged_ks) == {}, "keep_unmerged has cofactor defects")
    keep_unmerged_mass = exact_mass(keep_unmerged_ks)
    keep_unmerged_margin = target - keep_unmerged_mass
    require(keep_merged_mass > keep_unmerged_mass, "expected merged 77 to beat unmerged 70+88")

    # 4. Exhaustive exact optimum over optional dropping of {42, 47, 0..3 copies of 66}
    #    Core [2] + [60]*8 + [64]*2 already covers 2^6 (cnt=2), 3^1 (cnt>=8), 5^1 (cnt=8).
    core = [2] + [60] * 8 + [64] * 2
    best_mass = Fraction(-1, 1)
    best_label = ""
    best_ks: list[int] = []
    candidates_evaluated: list[dict[str, object]] = []

    for keep_42 in (False, True):
        for keep_47 in (False, True):
            for n_66 in range(4):
                base = list(core)
                if keep_42:
                    base.append(42)
                if keep_47:
                    base.append(47)
                base.extend([66] * n_66)
                rem = k_test - len(base)
                need_7 = (7 - 1) if keep_42 else 0
                need_11 = (11 - n_66) if n_66 > 0 else 0
                need_47 = (47 - 1) if keep_47 else 0

                upgrades: list[int] = []
                if need_11 > 0 and need_7 > 0:
                    # 77 = 7*11 is the smallest multiple of 11 >= 67 AND covers 7^1 simultaneously
                    upgrades.extend([77] * need_11)
                    if need_7 > need_11:
                        upgrades.extend([smallest_multiple_at_least(tail_k, 7)] * (need_7 - need_11))
                elif need_11 > 0:
                    upgrades.extend([smallest_multiple_at_least(tail_k, 11)] * need_11)
                elif need_7 > 0:
                    upgrades.extend([smallest_multiple_at_least(tail_k, 7)] * need_7)

                if need_47 > 0:
                    upgrades.extend([smallest_multiple_at_least(tail_k, 47)] * need_47)

                require(len(upgrades) <= rem, "upgrades exceed remaining tail slots")
                cand_ks = base + upgrades + [tail_k] * (rem - len(upgrades))
                defects = maximal_cofactor_defects(cand_ks)
                require(defects == {}, f"candidate has defects: {defects}")
                m_val = exact_mass(cand_ks)
                label = f"keep42={int(keep_42)}_keep47={int(keep_47)}_n66={n_66}"
                candidates_evaluated.append({
                    "label": label,
                    "mass": str(m_val),
                    "margin": str(target - m_val),
                    "upgrades_count": len(upgrades),
                })
                if m_val > best_mass:
                    best_mass = m_val
                    best_label = label
                    best_ks = cand_ks

    best_margin = target - best_mass
    require(best_label == "keep42=1_keep47=0_n66=0", f"unexpected global opt: {best_label}")
    require(best_mass == Fraction(899209, 75040), f"unexpected global opt mass: {best_mass}")
    require(best_margin == Fraction(1271, 75040), f"unexpected global opt margin: {best_margin}")
    require(keep_merged_mass < best_mass < m_naive_double < old_mass < target,
            "expected strict chain keep_merged < global_opt < naive_double < old_relaxed < 12")

    return {
        "q": 13,
        "w": width,
        "K": k_test,
        "t": t,
        "tail_k": tail_k,
        "low_orders": low_q13,
        "w76_parity_cap_map": {str(k): v for k, v in cap_map.items()},
        "old_relaxed_mass": str(old_mass),
        "old_relaxed_margin": str(old_margin),
        "old_relaxed_defects": {str(r): list(v) for r, v in old_defects.items()},
        "naive_double_mass": str(m_naive_double),
        "delta_cof_old": str(delta_cof_old),
        "keep_all_merged_mass": str(keep_merged_mass),
        "keep_all_merged_margin": str(keep_merged_margin),
        "keep_all_merged_upgrades": "8x77+46x94",
        "keep_all_unmerged_mass": str(keep_unmerged_mass),
        "keep_all_unmerged_margin": str(keep_unmerged_margin),
        "merge_gain_77": str(keep_merged_mass - keep_unmerged_mass),
        "global_opt_allow_drop_label": best_label,
        "global_opt_allow_drop_mass": str(best_mass),
        "global_opt_allow_drop_margin": str(best_margin),
        "global_opt_allow_drop_upgrades": "6x70",
        "margin_tightened_vs_old": True,
        "margin_chain": "keep_all_merged < global_opt_allow_drop < naive_double < old_relaxed < 12",
        "candidates_checked": len(candidates_evaluated),
    }


def compute_tail_bound(q: int, low: list[int], t: int, w: int, caps: list[int]) -> tuple[int, Fraction]:
    weights = sorted(low + [k for k, c in enumerate(caps, t) for _ in range(c)])
    target = Fraction(q - 1, 1)
    s = Fraction(0, 1)
    n = 0
    for k in weights:
        if s >= target:
            break
        s = s + Fraction(1, k)
        n = n + 1
    if s >= target:
        gap = target - (s - Fraction(1, weights[n - 1]))
        require(gap > 0, f"non-positive gap for q={q}, w={w}")
        return n, gap
    rem = (target - s) * (t + w)
    z = ceil_div(rem.numerator, rem.denominator)
    n_total = n + z
    gap = target - s - Fraction(z - 1, t + w)
    require(gap > 0 and gap <= Fraction(1, t + w), f"invalid strict margin for q={q}, w={w}: {gap}")
    require(s + Fraction(z, t + w) >= target, f"upper bracket failed for q={q}, w={w}")
    return n_total, gap


def main() -> None:
    t_start_ns = time.monotonic_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    cert_path = repo_dir.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave72",
        "review",
        "tail",
        "low_order_certificate.json",
    )
    require(cert_path.is_file(), f"certificate not found: {cert_path}")
    rows = json.loads(cert_path.read_text(encoding="utf-8"))

    expected_cfg = [(5, 311), (7, 879), (11, 2923), (13, 9933), (17, 12026), (19, 14772)]
    require([(r["q"], r["cutoff"]) for r in rows] == expected_cfg, "certificate config mismatch")

    expected_w256 = {5: 930, 7: 1499, 11: 2720, 13: 3572, 17: 4684, 19: 5283}
    expected_low = {
        5: [],
        7: [],
        11: [],
        13: [(4057, 2), (15887, 47), (28393, 42)],
        17: [(6359, 11), (13873, 24)],
        19: [],
    }

    total_orders = 0
    total_factor_incidences = 0
    low_q13_vals: list[int] = []
    t_q13 = 0
    w256_bounds: dict[str, int] = {}
    w512_bounds: dict[str, int] = {}
    w256_margins: dict[str, str] = {}
    w512_margins: dict[str, str] = {}
    w512_stats: dict[str, dict[str, int]] = {}

    for row in rows:
        q = int(row["q"])
        cutoff_x = int(row["cutoff"])
        mod_q2 = q * q
        t = ceil_div(cutoff_x, mod_q2)
        require([e for e, _ in row["orders"]] == list(range(mod_q2, cutoff_x, mod_q2)),
                f"order census mismatch for q={q}")

        seen: dict[int, int] = {}
        for e, fs in row["orders"]:
            total_orders = total_orders + 1
            seen_p: set[int] = set()
            prod_full = 1
            prod_prim = 1
            for p, a in fs:
                require(p not in seen_p and is_prime(p) and type(a) is int and a > 0,
                        f"invalid factor {(p, a)} for q={q}, e={e}")
                seen_p.add(p)
                total_factor_incidences = total_factor_incidences + 1
                pa = p ** a
                prod_full = prod_full * pa
                j = joint_order(p, e)
                if j == e:
                    prod_prim = prod_prim * pa
                if j % mod_q2 != 0:
                    continue
                k_val = j // mod_q2
                a2 = pow(2, k_val * q, p)
                a3 = pow(3, k_val * q, p)
                if a2 != 1 and a3 in (1, a2):
                    require(seen.get(p, k_val) == k_val, f"conflicting low order for p={p}")
                    seen[p] = k_val

            g_exact = gcd_2_3(e)
            require(prod_full == g_exact, f"full gcd mismatch for q={q}, e={e}")
            require(prod_prim == primitive_part(e), f"primitive part mismatch for q={q}, e={e}")

        low_items = sorted(seen.items())
        require(low_items == expected_low[q], f"low G1/G2 mismatch for q={q}: {low_items}")
        low_vals = sorted(seen.values())
        if q == 13:
            low_q13_vals = low_vals
            t_q13 = t

        tq0_ns = time.monotonic_ns()
        caps_512: list[int] = []
        nz_256 = 0
        nz_512 = 0
        for offset in range(512):
            kv = t + offset
            ev = mod_q2 * kv
            gp = primitive_part(ev)
            if gp > 1:
                nz_512 = nz_512 + 1
                if offset < 256:
                    nz_256 = nz_256 + 1
            caps_512.append(prime_filtered_cap(ev, gp))
        dt_ms = (time.monotonic_ns() - tq0_ns) // 1_000_000

        b256, g256 = compute_tail_bound(q, low_vals, t, 256, caps_512[:256])
        b512, g512 = compute_tail_bound(q, low_vals, t, 512, caps_512)
        require(b256 == expected_w256[q], f"w256 mismatch for q={q}: got {b256}, expected {expected_w256[q]}")
        require(b512 >= b256, f"w512 < w256 for q={q}")

        qs = str(q)
        w256_bounds[qs] = b256
        w512_bounds[qs] = b512
        w256_margins[qs] = str(g256)
        w512_margins[qs] = str(g512)
        w512_stats[qs] = {
            "t": t,
            "prim_gt1_256": nz_256,
            "prim_gt1_512": nz_512,
            "total_cap_256": sum(caps_512[:256]),
            "total_cap_512": sum(caps_512),
            "elapsed_ms": dt_ms,
        }

    require(total_orders == 192, f"expected 192 low orders, got {total_orders}")
    m6_result = solve_m6_q13_w8(low_q13_vals, t_q13, 8)
    total_ms = (time.monotonic_ns() - t_start_ns) // 1_000_000

    summary = {
        "track": "T03",
        "status": "PASS",
        "repo_dir": str(repo_dir),
        "low_orders_verified": total_orders,
        "factor_incidences_verified": total_factor_incidences,
        "m6_repaired_q13_w8": m6_result,
        "w256_gp_prime_bounds": w256_bounds,
        "w256_gp_prime_margins": w256_margins,
        "w512_gp_prime_bounds": w512_bounds,
        "w512_gp_prime_margins": w512_margins,
        "w512_stats": w512_stats,
        "total_elapsed_ms": total_ms,
    }
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
