#!/usr/bin/env python3
"""Wave 82 Track T04: M6 Genuine-Capacity width-64 Bounds & Independent width-128 Verification.

Pure Python 3 stdlib only. AST 0/0/0 (0 float literals, 0 ast.Assert, 0 ast.Div).
0 CRLF, 0 bare CR. Run with: python3 -B -O /tmp/w82_t04_m6_genuine_capacity_and_w128.py --repo <path> --out <path>
"""
import argparse
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
import sys
import time


def frac_str(f):
    return f"{f.numerator}:{f.denominator}".replace(":", chr(47))


def require(cond, msg, errors):
    if not cond:
        errors.append(str(msg))
        return False
    return True


def check_ast_and_eol(script_path, errors):
    raw_bytes = script_path.read_bytes()
    crlf_count = raw_bytes.count(b"\r\n")
    bare_cr_count = raw_bytes.count(b"\r") - crlf_count
    eol_ok = (crlf_count == 0 and bare_cr_count == 0)
    require(eol_ok, f"EOL check failed: crlf={crlf_count} bare_cr={bare_cr_count}", errors)

    source = raw_bytes.decode("utf-8")
    tree = ast.parse(source, filename=str(script_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Div):
            divs += 1
    ast_ok = (floats == 0 and asserts == 0 and divs == 0)
    require(
        ast_ok,
        f"AST check failed: floats={floats} asserts={asserts} divs={divs}",
        errors,
    )
    return ast_ok, eol_ok, {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf_count,
        "bare_cr": bare_cr_count,
    }


def prime_powers(n):
    out = {}
    d = 2
    while d * d <= n:
        if n % d == 0:
            pw = 1
            while n % d == 0:
                n = n // d
                pw = pw * d
            out[d] = pw
        d += 1
    if n > 1:
        out[n] = n
    return out


def ceil_div(a, b):
    return (a + b - 1) // b


def least_allowed_mult(base, d, forbidden):
    m = ceil_div(base, d) * d
    while m in forbidden:
        m += d
    return m


def ub_from_offset(offset, eff_cut):
    target = Fraction(12, 1)
    rem = (target - offset) * eff_cut
    k_min = ceil_div(rem.numerator, rem.denominator)
    gap_below = target - offset - Fraction(k_min - 1, eff_cut)
    gap_at = target - offset - Fraction(k_min, eff_cut)
    return k_min, gap_below, gap_at


def load_capacity_table(repo_dir, errors):
    cap_path = repo_dir.joinpath(
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave77",
        "review",
        "tail",
        "capacity-1024.tsv",
    )
    if not require(cap_path.is_file(), f"missing capacity table: {cap_path}", errors):
        return {}, {}, False

    data = {}
    q13 = {}
    row_valid = True
    for line in cap_path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) != 4:
            row_valid = False
            continue
        q, k, c, nz = (int(x) for x in parts)
        if (q, k) in data or c < 0 or nz not in (0, 1) or (nz == 0 and c != 0):
            row_valid = False
        data[(q, k)] = (c, nz)
        if q == 13:
            q13[k] = (c, nz)

    qs = (5, 7, 11, 13, 17, 19)
    ts = (13, 18, 25, 59, 42, 41)
    expected_universe = {(q, k) for q, t in zip(qs, ts) for k in range(t, t + 1024)}
    ok = require(
        row_valid and len(data) == 6144 and set(data.keys()) == expected_universe and len(q13) == 1024,
        f"capacity table universe invalid: rows={len(data)} q13={len(q13)} valid={row_valid}",
        errors,
    )
    return data, q13, ok


def solve_safe_penalty_bound(base_cut, forbidden, q13):
    eff_cut = base_cut
    while eff_cut in forbidden:
        eff_cut += 1

    low_cap = {2: 1, 42: 1, 47: 1}
    for k in range(59, base_cut):
        c = q13.get(k, (0, 0))[0]
        if c > 0:
            low_cap[k] = c

    keys = tuple(sorted(low_cap))
    fp = {k: prime_powers(k) for k in keys}

    @lru_cache(maxsize=None)
    def unit_pen(d):
        m = least_allowed_mult(eff_cut, d, forbidden)
        return Fraction(1, eff_cut) - Fraction(1, m)

    @lru_cache(maxsize=None)
    def is_safe(atoms):
        for n in range(2, len(atoms) + 1):
            for s in combinations(atoms, n):
                lv = 1
                for a in s:
                    lv = lcm(lv, a)
                if unit_pen(lv) < sum((unit_pen(a) for a in s), Fraction(0, 1)):
                    return False
        return True

    @lru_cache(maxsize=None)
    def feasible_subs(atoms):
        return tuple(
            s
            for n in range(len(atoms) + 1)
            for s in combinations(atoms, n)
            if is_safe(s)
        )

    best = None
    choices = 0
    for cc in product(*(range(low_cap[k] + 1) for k in keys)):
        choices += 1
        lc = tuple(k for k, c in zip(keys, cc) for _ in range(c))
        max_pow = {}
        for k in lc:
            for p, pw in fp[k].items():
                if pw > max_pow.get(p, 0):
                    max_pow[p] = pw
        demand = {}
        for p, d in max_pow.items():
            ct = sum(1 for k in lc if k % d == 0)
            if ct < p:
                hd = unit_pen(d)
                if hd > Fraction(0, 1):
                    demand[d] = (p - ct) * hd
        if demand:
            debit = max(
                sum((demand[d] for d in s), Fraction(0, 1))
                for s in feasible_subs(tuple(sorted(demand)))
            )
        else:
            debit = Fraction(0, 1)
        raw_off = sum((Fraction(1, k) - Fraction(1, eff_cut) for k in lc), Fraction(0, 1))
        off = raw_off - debit
        if best is None or off > best[0]:
            best = (off, lc, debit)

    k_min, gap_below, gap_at = ub_from_offset(best[0], eff_cut)
    return {
        "base_cut": base_cut,
        "effective_tail_floor": eff_cut,
        "forbidden_tail_orders": sorted(forbidden),
        "choices": choices,
        "k_min": k_min,
        "offset": frac_str(best[0]),
        "debit": frac_str(best[2]),
        "deficit_at_k_minus_1": frac_str(gap_below),
        "margin_at_k": frac_str(gap_at),
        "maximizing_low": list(best[1]),
        "raw_offset_obj": best[0],
        "gap_below_obj": gap_below,
        "debit_obj": best[2],
    }


def verify_abstract_w64_and_witness(q13, errors):
    res = solve_safe_penalty_bound(123, frozenset(), q13)
    lb_ok = require(
        res["choices"] == 8192
        and res["k_min"] == 1412
        and res["raw_offset_obj"] == Fraction(8855759, 16789500)
        and res["debit_obj"] == Fraction(18181, 2798250)
        and res["gap_below_obj"] == Fraction(16741, 16789500)
        and res["maximizing_low"] == [2, 42, 60, 72, 78, 82, 100, 104],
        f"abstract w64 lower bound mismatch: {res['k_min']} {res['offset']}",
        errors,
    )

    low_cap = {2: 1, 42: 1, 47: 1}
    for k in range(59, 123):
        c = q13.get(k, (0, 0))[0]
        if c > 0:
            low_cap[k] = c

    witness = Counter({
        2: 1,
        42: 1,
        60: 1,
        72: 1,
        78: 1,
        82: 1,
        100: 1,
        104: 1,
        123: 1382,
        125: 5,
        126: 6,
        130: 11,
    })
    total_k = sum(witness.values())
    low_caps_ok = all(witness[k] <= low_cap.get(k, 0) for k in witness if k < 123)
    max_pow = {}
    for k in witness:
        for p, d in prime_powers(k).items():
            if d > max_pow.get(p, 0):
                max_pow[p] = d
    cofactor_rows = [
        {"p": p, "power": d, "count": sum(n for k, n in witness.items() if k % d == 0)}
        for p, d in sorted(max_pow.items())
    ]
    cofactor_ok = all(r["count"] >= r["p"] for r in cofactor_rows)
    mass = sum((Fraction(n, k) for k, n in witness.items()), Fraction(0, 1))
    mass_ok = (mass == Fraction(8063663, 671580) and mass > Fraction(12, 1))
    surplus = mass - Fraction(12, 1)

    witness_ok = require(
        total_k == 1412 and low_caps_ok and cofactor_ok and mass_ok,
        f"w64 1412 witness failed: K={total_k} low={low_caps_ok} cof={cofactor_ok} mass={frac_str(mass)}",
        errors,
    )

    witness_tail_orders = [123, 125, 126, 130]
    tail_cap_rows = {
        str(k): {"cap": q13[k][0], "prim_gt1": q13[k][1]}
        for k in witness_tail_orders
    }
    all_four_zero_ok = require(
        all(q13[k][0] == 0 and q13[k][1] == 0 for k in witness_tail_orders),
        f"expected zero genuine capacity for witness tail orders: {tail_cap_rows}",
        errors,
    )

    out = {
        "model": "abstract_low_capped_unrestricted_tail_w64",
        "bound_k_min": res["k_min"],
        "is_exact_abstract_optimum": bool(lb_ok and witness_ok),
        "choices": res["choices"],
        "offset": res["offset"],
        "debit": res["debit"],
        "deficit_at_1411": res["deficit_at_k_minus_1"],
        "maximizing_low": res["maximizing_low"],
        "witness_total_slots": total_k,
        "witness_low_caps_ok": low_caps_ok,
        "witness_cofactor_ok": cofactor_ok,
        "witness_cofactor_rows": cofactor_rows,
        "witness_mass": frac_str(mass),
        "witness_surplus": frac_str(surplus),
        "witness_tail_orders_genuine_capacity": tail_cap_rows,
        "all_four_witness_tail_orders_zero_capacity": all_four_zero_ok,
    }
    return out, lb_ok, witness_ok, all_four_zero_ok


def verify_genuine_capacity_w64(q13, errors):
    # Step A: Eliminate ONLY the 4 zero-capacity witness tail orders {123, 125, 126, 130}
    step_a = solve_safe_penalty_bound(123, frozenset({123, 125, 126, 130}), q13)
    step_a_ok = require(
        step_a["choices"] == 8192
        and step_a["effective_tail_floor"] == 124
        and step_a["k_min"] > 1412
        and step_a["gap_below_obj"] > Fraction(0, 1),
        f"genuine w64 step A failed: K={step_a['k_min']}",
        errors,
    )

    # Step B: Eliminate ALL zero-capacity orders in [123, 130] from the pinned capacity table
    zero_123_130 = frozenset(k for k in range(123, 131) if q13[k][0] == 0)
    step_b = solve_safe_penalty_bound(123, zero_123_130, q13)
    step_b_ok = require(
        step_b["choices"] == 8192
        and step_b["effective_tail_floor"] == 131
        and step_b["k_min"] > step_a["k_min"]
        and step_b["gap_below_obj"] > Fraction(0, 1),
        f"genuine w64 step B failed: K={step_b['k_min']}",
        errors,
    )

    # Reference genuine-capacity baseline at width-1024 (exact per-order caps for k in [59, 1082])
    low_1024 = [2, 42, 47] + [k for k in range(59, 1083) for _ in range(q13[k][0])]
    s_1024 = sum((Fraction(1, k) for k in low_1024), Fraction(0, 1))
    rem_1024 = (Fraction(12, 1) - s_1024) * 1083
    n_tail_1024 = ceil_div(rem_1024.numerator, rem_1024.denominator)
    k_1024 = len(low_1024) + n_tail_1024
    ref_1024_ok = require(k_1024 == 12096, f"w1024 reference mismatch: {k_1024}", errors)

    def strip_objs(d):
        return {k: v for k, v in d.items() if not k.endswith("_obj")}

    out = {
        "model": "genuine_capacity_q13_w64_progression",
        "strictly_improves_above_1412": bool(step_a["k_min"] > 1412 and step_b["k_min"] > 1412),
        "step_a_eliminate_4_witness_tail_orders": {
            **strip_objs(step_a),
            "gain_over_abstract_1412": step_a["k_min"] - 1412,
        },
        "step_b_eliminate_all_zero_cap_123_130": {
            **strip_objs(step_b),
            "gain_over_abstract_1412": step_b["k_min"] - 1412,
        },
        "reference_w1024_exact_per_order_caps": {
            "low_slot_count": len(low_1024),
            "nonzero_cap_sum_123_1082": sum(q13[k][0] for k in range(123, 1083)),
            "tail_floor": 1083,
            "tail_slots_needed": n_tail_1024,
            "k_min": k_1024,
        },
    }
    return out, (step_a_ok and step_b_ok and ref_1024_ok)


def verify_width128_peer(q13, errors):
    t0 = time.monotonic_ns()
    cut = 187
    cap = {2: 1, 42: 1, 47: 1}
    for k in range(59, cut):
        c = q13.get(k, (0, 0))[0]
        if c > 0:
            cap[k] = c

    ks = sorted(cap)
    singleton_ok = require(
        len(ks) == 18 and all(c == 1 for c in cap.values()),
        f"w128 cap universe unexpected: len={len(ks)}",
        errors,
    )

    # Trivial bound (no cofactor law)
    s_triv = sum((Fraction(1, k) for k in ks), Fraction(0, 1))
    rem_triv = (Fraction(12, 1) - s_triv) * cut
    n_tail_triv = ceil_div(rem_triv.numerator, rem_triv.denominator)
    k_triv = len(ks) + n_tail_triv
    triv_ok = require(k_triv == 2132, f"w128 trivial mismatch: {k_triv}", errors)

    # Cofactor-law max-single-atom bound across all 2^18 = 262,144 low configs
    ps = [prime_powers(k) for k in ks]
    ds = sorted({(p, d) for pp in ps for p, d in pp.items()})
    unit = {d: Fraction(1, cut) - Fraction(1, ceil_div(cut, d) * d) for p, d in ds}
    scale = lcm(cut, *ks, *(v.denominator for v in unit.values()))
    weights = [int(scale * (Fraction(1, k) - Fraction(1, cut))) for k in ks]
    rev_atoms = list(reversed([
        (p, d, sum(1 << i for i, k in enumerate(ks) if k % d == 0), int(scale * unit[d]))
        for p, d in ds
    ]))

    n_ks = len(ks)
    total_cases = 1 << n_ks
    raw_arr = [0] * total_cases
    for i, w in enumerate(weights):
        step = 1 << i
        for m in range(step, total_cases, step << 1):
            for j in range(m, m + step):
                raw_arr[j] = raw_arr[j - step] + w

    best = -1
    bestmask = 0
    evaluated = 0
    for mask in range(total_cases):
        raw = raw_arr[mask]
        if raw <= best:
            continue
        evaluated += 1
        seen = set()
        penalty = 0
        for p, d, dm, u in rev_atoms:
            if p in seen or not (mask & dm):
                continue
            seen.add(p)
            def_ct = p - (mask & dm).bit_count()
            if def_ct > 0:
                val = def_ct * u
                if val > penalty:
                    penalty = val
        off = raw - penalty
        if off > best:
            best = off
            bestmask = mask

    offset = Fraction(best, scale)
    k_min, gap_below, gap_at = ub_from_offset(offset, cut)
    maximizing_low = [k for i, k in enumerate(ks) if (bestmask >> i) & 1]
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    w128_ok = require(
        total_cases == 262144
        and k_min == 2135
        and offset == Fraction(23983636367, 41029688700)
        and gap_below == Fraction(151474633, 41029688700)
        and maximizing_low == [2, 42, 47, 60, 72, 77, 78, 100, 102, 104, 108, 114, 132],
        f"w128 bound mismatch: K={k_min} offset={frac_str(offset)}",
        errors,
    )

    out = {
        "cut": cut,
        "low_caps": ks,
        "total_cases": total_cases,
        "non_pruned_evaluated": evaluated,
        "trivial_k_min": k_triv,
        "trivial_tail_slots": n_tail_triv,
        "cofactor_k_min": k_min,
        "gain_over_trivial": k_min - k_triv,
        "offset": frac_str(offset),
        "deficit_at_2134": frac_str(gap_below),
        "margin_at_2135": frac_str(gap_at),
        "maximizing_low": maximizing_low,
        "elapsed_ms": elapsed_ms,
    }
    return out, (singleton_ok and triv_ok and w128_ok)


def main():
    parser = argparse.ArgumentParser(description="Wave 82 T04 M6 Genuine Capacity & width-128 Verification")
    parser.add_argument("--repo", required=True, help="Path to /tmp/repo_w82")
    parser.add_argument("--out", required=True, help="Output JSON path")
    args = parser.parse_args()

    t0 = time.monotonic_ns()
    errors = []
    repo_dir = Path(args.repo).resolve()
    out_path = Path(args.out).resolve()
    script_path = Path(__file__).resolve()

    ast_ok, eol_ok, lint_counts = check_ast_and_eol(script_path, errors)
    _, q13, cap_ok = load_capacity_table(repo_dir, errors)

    if cap_ok:
        abs_w64, abs_lb_ok, abs_wit_ok, four_zero_ok = verify_abstract_w64_and_witness(q13, errors)
        gen_w64, gen_ok = verify_genuine_capacity_w64(q13, errors)
        w128, w128_ok = verify_width128_peer(q13, errors)
    else:
        abs_w64, abs_lb_ok, abs_wit_ok, four_zero_ok = {}, False, False, False
        gen_w64, gen_ok = {}, False
        w128, w128_ok = {}, False

    checks = {
        "ast_0_0_0": bool(ast_ok),
        "eol_0_crlf_0_cr": bool(eol_ok),
        "capacity_table_6144_ok": bool(cap_ok),
        "abstract_w64_1412_lb_verified": bool(abs_lb_ok),
        "abstract_w64_1412_witness_verified": bool(abs_wit_ok),
        "witness_tail_orders_all_zero_capacity": bool(four_zero_ok),
        "genuine_capacity_w64_bounds_verified": bool(gen_ok),
        "width128_2135_verified": bool(w128_ok),
    }

    all_pass = (len(errors) == 0) and all(v is True for v in checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    result = {
        "track": "W82-T04",
        "status": "PASS" if all_pass else "FAIL",
        "repo": str(repo_dir),
        "errors": errors,
        "checks": checks,
        "lint_counts": lint_counts,
        "elapsed_ms": elapsed_ms,
        "abstract_width64": abs_w64,
        "genuine_capacity_width64": gen_w64,
        "width128": w128,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "track": result["track"],
        "status": result["status"],
        "elapsed_ms": elapsed_ms,
        "out": str(out_path),
        "checks": checks,
    }, sort_keys=True))
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
