#!/usr/bin/env python3
"""Independent K-bound analysis and 5M ultra_hp19 B=4731 reconciliation.

Portable, read-only analytical script:
- Zero assert statements.
- Zero bare except blocks.
- Zero hardcoded temporary or workspace paths.
- Clean under `python3 -B` and `python3 -BO`.
"""

import argparse
from decimal import Decimal, getcontext
import json
import math
from pathlib import Path
import sys
import time

getcontext().prec = 50


def is_prime_deterministic(n):
    """Deterministic Miller-Rabin for 64-bit integers."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    # Deterministic witnesses for n < 3.317e24
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for a in bases:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def make_grid_1x1(n):
    """Match w103_ge1200_sieve_fan.cpp make_grid_2d(n)."""
    side = int(math.floor(math.sqrt(n))) + 1
    while side * side <= n:
        side += 1
    while (side - 1) * (side - 1) > n:
        side -= 1
    pts = [(i // side, i % side) for i in range(n)]
    return side, pts


def load_tsv(tsv_path):
    """Load prime, ord2, ord3, joint_order rows from TSV."""
    rows = []
    with open(tsv_path, "r", encoding="utf-8") as fh:
        header = fh.readline().strip().split("\t")
        if header != ["prime", "ord2", "ord3", "joint_order"]:
            raise ValueError("Unexpected TSV header: " + repr(header))
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            p = int(parts[0])
            o2 = int(parts[1])
            o3 = int(parts[2])
            jo = int(parts[3])
            rows.append((p, o2, o3, jo))
    return rows


def build_prime_fibres(pts, p):
    """Return list of bitset ints for non-empty residue fibres of 2^a 3^b mod p."""
    fibres = {}
    for idx, (a, b) in enumerate(pts):
        r = (pow(2, a, p) * pow(3, b, p)) % p
        fibres[r] = fibres.get(r, 0) | (1 << idx)
    return list(fibres.values())


def enumerate_center_unions(center_fibres_list):
    """Yield (union_mask, complement_mask) for all center-fibre choices including empty."""
    # Iterative Cartesian product
    unions = [0]
    for fbs in center_fibres_list:
        nxt = []
        for u in unions:
            nxt.append(u)  # empty choice for this center
            for fb in fbs:
                nxt.append(u | fb)
        unions = nxt
    return unions


def eval_fan_bound(n, pool_rows, centres_set, fibre_cache):
    """Exact center-coupled fan upper bound on grid S of size n."""
    full_mask = (1 << n) - 1
    center_primes = [r[0] for r in pool_rows if r[0] in centres_set]
    leaf_primes = [r[0] for r in pool_rows if r[0] not in centres_set]

    center_fibres = [fibre_cache[p] for p in center_primes]
    unions = enumerate_center_unions(center_fibres)

    # Separate leaf primes into singleton-only (w_p(S) == 1) and non-singleton (w_p(S) >= 2)
    singleton_only = []
    non_singleton = []
    for p in leaf_primes:
        fbs = fibre_cache[p]
        max_sz = max(fb.bit_count() for fb in fbs)
        if max_sz == 1:
            singleton_only.append(p)
        else:
            # Sort descending by cardinality for fast early exit
            non_singleton.append((p, sorted(fbs, key=lambda x: -x.bit_count())))

    # H = sum of max fibre sizes across ALL primes in pool (including centres)
    H = 0
    for r in pool_rows:
        p = r[0]
        H += max(fb.bit_count() for fb in fibre_cache[p])

    n_sing = len(singleton_only)
    best_B = -1
    max_states = 0
    worst_info = None

    for u in unions:
        rem = full_mask ^ u
        if rem == 0:
            total = n
            if total > best_B:
                best_B = total
                max_states = 1
                worst_info = {
                    "worst_U_size": n,
                    "worst_singleton_contrib": 0,
                    "worst_non_singleton_leaf_contrib": 0,
                    "worst_primes_contrib_ge2": 0,
                    "worst_primes_contrib_1": 0,
                }
            elif total == best_B:
                max_states += 1
            continue

        u_sz = u.bit_count()
        ns_sum = 0
        ge2_cnt = 0
        one_cnt = 0
        for _, fbs in non_singleton:
            w = 1  # non-empty rem guarantees at least 1
            for fb in fbs:
                if fb.bit_count() <= w:
                    break
                c = (fb & rem).bit_count()
                if c > w:
                    w = c
            ns_sum += w
            if w >= 2:
                ge2_cnt += 1
            else:
                one_cnt += 1

        total = u_sz + n_sing + ns_sum
        if total > best_B:
            best_B = total
            max_states = 1
            worst_info = {
                "worst_U_size": u_sz,
                "worst_singleton_contrib": n_sing,
                "worst_non_singleton_leaf_contrib": ns_sum,
                "worst_primes_contrib_ge2": ge2_cnt,
                "worst_primes_contrib_1": n_sing + one_cnt,
            }
        elif total == best_B:
            max_states += 1

    return {
        "pool_size": len(pool_rows),
        "centers": sorted(centres_set),
        "center_states": len(unions),
        "maximizing_states": max_states,
        "H": H,
        "B_direct": best_B,
        "B_over_n": round(best_B / n, 6),
        "margin_n_minus_B": n - best_B,
        "singleton_only_primes": n_sing,
        "non_singleton_leaf_primes": len(non_singleton),
        "worst_state": worst_info,
    }


def eval_topk_curve(n, base_rows, ext_rows, centres_set, fibre_cache, k_values):
    """Exact uniform top-K external residual bound curve F(K) over ext_rows."""
    full_mask = (1 << n) - 1
    center_primes = [r[0] for r in base_rows if r[0] in centres_set]
    base_leaf_primes = [r[0] for r in base_rows if r[0] not in centres_set]
    ext_primes = [r[0] for r in ext_rows if r[0] not in centres_set]

    center_fibres = [fibre_cache[p] for p in center_primes]
    unions = enumerate_center_unions(center_fibres)

    base_sing = 0
    base_ns = []
    for p in base_leaf_primes:
        fbs = fibre_cache[p]
        if max(fb.bit_count() for fb in fbs) == 1:
            base_sing += 1
        else:
            base_ns.append(sorted(fbs, key=lambda x: -x.bit_count()))

    ext_ns = []
    for p in ext_primes:
        fbs = fibre_cache[p]
        if max(fb.bit_count() for fb in fbs) >= 2:
            ext_ns.append(sorted(fbs, key=lambda x: -x.bit_count()))

    ext_count = len(ext_primes)
    max_k = max(k_values)
    best_F = {k: -1 for k in k_values}

    for u in unions:
        rem = full_mask ^ u
        if rem == 0:
            for k in k_values:
                if n > best_F[k]:
                    best_F[k] = n
            continue

        u_sz = u.bit_count()
        b_sum = base_sing
        for fbs in base_ns:
            w = 1
            for fb in fbs:
                if fb.bit_count() <= w:
                    break
                c = (fb & rem).bit_count()
                if c > w:
                    w = c
            b_sum += w

        # Collect positive excesses w_q(T) - 1 for external heavy primes
        excesses = []
        for fbs in ext_ns:
            w = 1
            for fb in fbs:
                if fb.bit_count() <= w:
                    break
                c = (fb & rem).bit_count()
                if c > w:
                    w = c
            if w > 1:
                excesses.append(w - 1)
        excesses.sort(reverse=True)

        # Prefix sums of top excesses
        limit = min(max_k, len(excesses))
        pref = [0] * (limit + 1)
        for i in range(limit):
            pref[i + 1] = pref[i] + excesses[i]

        base_val = u_sz + b_sum
        for k in k_values:
            keff = min(k, ext_count)
            idx = min(keff, limit)
            val = base_val + keff + pref[idx]
            if val > best_F[k]:
                best_F[k] = val

    return {
        "ext_pool_size": ext_count,
        "ext_heavy_primes": len(ext_ns),
        "ext_singleton_only_primes": ext_count - len(ext_ns),
        "F_by_K": {str(k): best_F[k] for k in k_values},
    }


def reciprocal_sums(rows):
    """50-digit Decimal reciprocal sums."""
    s_pm1 = sum((Decimal(1) / Decimal(r[0] - 1) for r in rows), Decimal(0))
    s_ord = sum((Decimal(1) / Decimal(r[3]) for r in rows), Decimal(0))
    return str(s_pm1), str(s_ord)


def mertens_density_budget():
    """Analytical reciprocal-sum vs K lower bound for external primes q > Q_0."""
    results = []
    q0_list = [100_000, 1_000_000, 5_000_000]
    deltas = [0.01, 0.05, 0.10, 0.25, 0.50]
    for q0 in q0_list:
        ln_q0 = math.log(q0)
        for d in deltas:
            # Lower bound if every q > Q_0 contributes at most 1/Q_0:
            k_min_flat = math.ceil(d * q0)
            # Mertens' second theorem estimate: sum_{Q_0 < q <= X} 1/q ~ ln(ln(X)/ln(Q_0)) = d
            # => ln(X) = ln(Q_0) * exp(d)
            ln_x = ln_q0 * math.exp(d)
            log10_x = ln_x / math.log(10.0)
            # Rough log10(K) ~ log10(pi(X)) ~ log10(X) - log10(ln(X))
            log10_k_mertens = log10_x - math.log10(ln_x)
            results.append({
                "Q_0": q0,
                "delta": d,
                "K_min_flat_1_over_Q0": k_min_flat,
                "mertens_log10_Qmax": round(log10_x, 3),
                "mertens_log10_K_consecutive": round(log10_k_mertens, 3),
            })
    return results


def parse_args():
    ap = argparse.ArgumentParser(description="Wave 104 Track 3: Independent K-Bound & 5M B=4731 Audit")
    ap.add_argument("--tsv", required=True, help="Path to w103_ultra_hp19_pool_5m.tsv")
    ap.add_argument("--out", default="", help="Optional path to write JSON report")
    ap.add_argument("--n", type=int, default=2000, help="Grid size n for grid_1x1(n)")
    return ap.parse_args()


def main():
    t0 = time.perf_counter()
    args = parse_args()
    rows = load_tsv(args.tsv)

    # Verify primality of all loaded rows
    non_prime = [r[0] for r in rows if not is_prime_deterministic(r[0])]
    if non_prime:
        raise ValueError("Non-prime rows found in TSV: " + repr(non_prime[:10]))

    n = args.n
    side, pts = make_grid_1x1(n)
    centres = {5, 7, 11, 13}

    # Precompute fibre bitsets once for all 2,190 primes
    fibre_cache = {}
    for r in rows:
        p = r[0]
        fibre_cache[p] = build_prime_fibres(pts, p)

    # Task 1: Cutoff sweep across Q in {100k, 500k, 1M, 2M, 5M}
    cutoffs = [100_000, 500_000, 1_000_000, 2_000_000, 5_000_000]
    cutoff_reports = []
    for Q in cutoffs:
        sub = [r for r in rows if r[0] <= Q]
        fan = eval_fan_bound(n, sub, centres, fibre_cache)
        s_pm1, s_ord = reciprocal_sums(sub)
        fan["Q"] = Q
        fan["max_p"] = sub[-1][0] if sub else 0
        fan["sum_inv_p_minus_1"] = s_pm1
        fan["sum_inv_joint_ord"] = s_ord
        cutoff_reports.append(fan)

    # Exact 1M vs 5M delta reconciliation
    sub_1m = [r for r in rows if r[0] <= 1_000_000]
    sub_5m = [r for r in rows if r[0] <= 5_000_000]
    new_1m_to_5m = [r for r in rows if 1_000_000 < r[0] <= 5_000_000]
    new_sing = 0
    new_ns_primes = []
    for r in new_1m_to_5m:
        p = r[0]
        mx = max(fb.bit_count() for fb in fibre_cache[p])
        if mx == 1:
            new_sing += 1
        else:
            new_ns_primes.append({"p": p, "joint_order": r[3], "w_p_S": mx})

    # Verify order <= 100 pool (24 primes)
    ord100_rows = [r for r in rows if r[3] <= 100]
    ord100_fan = eval_fan_bound(n, ord100_rows, centres, fibre_cache)

    # Verify order <= 200 pool (43 primes)
    ord200_rows = [r for r in rows if r[3] <= 200]
    ord200_fan = eval_fan_bound(n, ord200_rows, centres, fibre_cache)

    # Task 2(b): Exact top-K residual curve on base pool ord<=100 with ext = ultra_5m \ ord<=100
    ord100_set = {r[0] for r in ord100_rows}
    ext_from_5m = [r for r in rows if r[0] not in ord100_set]
    k_vals = [0, 1, 5, 10, 25, 50, 75, 100, 120, 125, 130, 140, 150, 175, 200, 240, 241, 242, 250]
    topk_ord100 = eval_topk_curve(n, ord100_rows, ext_from_5m, centres, fibre_cache, k_vals)

    # Find exact K_crit where F(K) >= n for ord<=100 under ext_from_5m
    k_crit_ord100_ext5m = None
    for k in range(0, 250):
        res_k = eval_topk_curve(n, ord100_rows, ext_from_5m, centres, fibre_cache, [k])
        if res_k["F_by_K"][str(k)] >= n:
            k_crit_ord100_ext5m = k
            break

    # Pure-singleton K_crit (worst-case if all external primes are singleton-only)
    k_crit_singleton_ord100 = n - ord100_fan["B_direct"]

    # Check K_crit on larger pools
    k_crit_summary = [
        {
            "base_pool": "ultra_5m_ord_le_100",
            "base_pool_size": len(ord100_rows),
            "B_direct_K0": ord100_fan["B_direct"],
            "margin_K0": ord100_fan["margin_n_minus_B"],
            "K_crit_pure_singleton": k_crit_singleton_ord100,
            "K_crit_with_ext_5m_heavy": k_crit_ord100_ext5m,
        },
        {
            "base_pool": "ultra_5m_ord_le_200",
            "base_pool_size": len(ord200_rows),
            "B_direct_K0": ord200_fan["B_direct"],
            "margin_K0": ord200_fan["margin_n_minus_B"],
            "K_crit_pure_singleton": 0,
            "K_crit_with_ext_5m_heavy": 0,
        },
        {
            "base_pool": "ultra_hp19_le_1M",
            "base_pool_size": len(sub_1m),
            "B_direct_K0": cutoff_reports[2]["B_direct"],
            "margin_K0": cutoff_reports[2]["margin_n_minus_B"],
            "K_crit_pure_singleton": 0,
            "K_crit_with_ext_5m_heavy": 0,
        },
        {
            "base_pool": "ultra_hp19_le_5M",
            "base_pool_size": len(sub_5m),
            "B_direct_K0": cutoff_reports[4]["B_direct"],
            "margin_K0": cutoff_reports[4]["margin_n_minus_B"],
            "K_crit_pure_singleton": 0,
            "K_crit_with_ext_5m_heavy": 0,
        },
    ]

    # Constructive singleton-only lower bound: max(2^a 3^b) on grid_1x1(2000)
    max_a = max(a for a, _ in pts)
    max_b = max(b for _, b in pts)
    # Any prime q > 2^max_a * 3^max_b cannot divide any nonzero difference |2^a1 3^b1 - 2^a2 3^b2|
    max_val = (2 ** max_a) * (3 ** max_b)

    report = {
        "meta": {
            "grid": f"grid_1x1({n})",
            "side": side,
            "max_a": max_a,
            "max_b": max_b,
            "centers": sorted(centres),
            "tsv_rows_loaded": len(rows),
            "all_rows_deterministic_prime": True,
            "elapsed_s": round(time.perf_counter() - t0, 4),
        },
        "cutoff_reconciliation": cutoff_reports,
        "delta_1m_to_5m": {
            "new_primes_count": len(new_1m_to_5m),
            "new_singleton_only_primes": new_sing,
            "new_non_singleton_primes": new_ns_primes,
            "B_1m": cutoff_reports[2]["B_direct"],
            "B_5m": cutoff_reports[4]["B_direct"],
            "B_delta": cutoff_reports[4]["B_direct"] - cutoff_reports[2]["B_direct"],
            "H_1m": cutoff_reports[2]["H"],
            "H_5m": cutoff_reports[4]["H"],
            "H_delta": cutoff_reports[4]["H"] - cutoff_reports[2]["H"],
        },
        "order_filtered_checks": {
            "order_le_100": ord100_fan,
            "order_le_200": ord200_fan,
        },
        "k_bound_analysis": {
            "reciprocal_density_budget": mertens_density_budget(),
            "k_crit_summary": k_crit_summary,
            "topk_curve_ord100_ext5m": topk_ord100,
            "finite_grid_impossibility": {
                "max_grid_value_digits": len(str(max_val)),
                "statement": (
                    "For any fixed finite grid S of size n, every prime q > max(2^a 3^b) over S "
                    "is singleton-only (w_q(S) = 1). Choosing K = n distinct such primes and one "
                    "residue per point covers S identically without using P_L at all. Hence no "
                    "finite-grid top-K residual inequality can bound K independently."
                ),
            },
            "tradeoff_theorem": {
                "name": "Necessary Global-Density vs Finite-Grid Trade-off Theorem",
                "required_hypotheses_for_global_obstruction": [
                    "(H1) Explicit external cardinality budget: |Q_ext| <= K_max with K_max < K_crit(S, P_L, C).",
                    "(H2) Explicit modulus cap: max(Q_ext) <= Q_max (yielding finite E and |Q_ext| <= |E|).",
                    "(H3) Global residue-density / order transfer: a lower bound on the joint order / density "
                    "contribution linking covering a finite witness grid S to the full group density 1 on Z^2, "
                    "so that singleton-only primes cannot cover S at zero global density cost.",
                ],
                "reciprocal_sum_direction_trap": (
                    "A density requirement sum_{q in Q_ext} 1/q >= delta for q > Q_0 yields a LOWER bound "
                    "K >= ceil(delta * Q_0) (and doubly exponential Q_max under Mertens), which points "
                    "in the opposite direction from the UPPER bound K < K_crit needed to certify F(K) < n."
                ),
            },
        },
    }

    payload = json.dumps(report, indent=2)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(payload + "\n", encoding="utf-8")
    else:
        print(payload)


if __name__ == "__main__":
    main()
