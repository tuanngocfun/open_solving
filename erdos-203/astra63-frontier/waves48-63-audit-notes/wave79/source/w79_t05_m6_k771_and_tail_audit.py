#!/usr/bin/env python3
"""Wave 79 Track 5: M6 Abstract K>=771 Independent Audit & Tightening + width-1024 Verification.

Strict requirements:
- Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w79)
- Fail-closed (explicit checks, non-zero exit on error)
- AST 0/0/0: 0 float literals, 0 assert statements, 0 ast.Div operators
- Emits EXACTLY ONE JSON object line on stdout
"""
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, lcm
from pathlib import Path
import json
import os
import re
import sys
import time


def require(cond, msg, errors):
    if not cond:
        errors.append(str(msg))
        return False
    return True


def check_ast_0_0_0(script_path, errors):
    source = script_path.read_text(encoding="utf-8")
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
    ok = (floats == 0 and asserts == 0 and divs == 0)
    require(
        ok,
        f"AST check failed: floats={floats} asserts={asserts} divs={divs}",
        errors,
    )
    return ok, {"floats": floats, "asserts": asserts, "divs": divs}


def prime_factors(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n = n // d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def is_prime(p):
    if p < 2:
        return False
    if p % 2 == 0:
        return p == 2
    d = 3
    while d * d <= p:
        if p % d == 0:
            return False
        d += 2
    return True


def parity_cap_unfiltered(e, g):
    step = lcm(e, 2)
    n = 0
    v = 1
    while v * (1 + (n + 1) * step) <= g:
        n += 1
        v = v * (1 + n * step)
    if not (v <= g < v * (1 + (n + 1) * step)):
        raise ValueError(f"parity_cap bracket failed for e={e}")
    return n


def exact_prim_and_cap(e):
    g = gcd((1 << e) - 1, 3 ** e - 1)
    for r in prime_factors(e):
        if g == 1:
            break
        sub = gcd(g, gcd((1 << (e // r)) - 1, 3 ** (e // r) - 1))
        while sub > 1:
            g = g // sub
            sub = gcd(g, sub)
    step = lcm(e, 2)
    j = 1
    c = 0
    prod = 1
    while prod * (1 + step * j) <= g:
        cand = 1 + step * j
        if is_prime(cand):
            prod = prod * cand
            c += 1
        j += 1
    if not (prod <= g < prod * (1 + step * j)):
        raise ValueError(f"exact_prim_and_cap bracket failed for e={e}")
    return c, (1 if g > 1 else 0)


def max_cofactor_defects(ks):
    result = {}
    primes = sorted({p for k in ks for p in prime_factors(k)})
    for r in primes:
        power = r
        while any(k % (power * r) == 0 for k in ks):
            power = power * r
        ct = sum(1 for k in ks if k % power == 0)
        if ct < r:
            result[str(r)] = [power, ct, r]
    return result


def frac_mass(ks):
    return sum((Fraction(1, k) for k in ks), Fraction(0, 1))


def frac_str(f):
    return f"{f.numerator}/{f.denominator}"


def solve_abstract_dp(cut, low_caps, atoms, allow_drop=True, fixed_base=None):
    """Exact rational DP for abstract parity-cap/cofactor relaxation.

    For each K, upper(K) = frac_mass(low) + (K - len(low))/cut - min_penalty(req)
                         = K/cut + (frac_mass(low) - len(low)/cut - min_penalty(req)).
    So the maximizing low-slot choice is independent of K.
    """
    m_count = len(atoms)
    opts = []
    for mask in range(1, 1 << m_count):
        bs = tuple(1 if (mask & (1 << i)) else 0 for i in range(m_count))
        d = 1
        for r, b in zip(atoms, bs):
            if b:
                d = lcm(d, r)
        k = ((cut + d - 1) // d) * d
        cost = Fraction(1, cut) - Fraction(1, k)
        opts.append((bs, cost, k))

    @lru_cache(None)
    def min_penalty(state):
        if not any(state):
            return Fraction(0, 1), ()
        choices = []
        for bs, cost, k in opts:
            ns = tuple(max(0, a - b) for a, b in zip(state, bs))
            if ns == state:
                continue
            rest, path = min_penalty(ns)
            choices.append((rest + cost, (k,) + path))
        return min(choices)

    keys = sorted(low_caps.keys())
    ranges = [range(low_caps[k] + 1) if allow_drop else (low_caps[k],) for k in keys]
    base = list(fixed_base) if fixed_base else []
    best = None
    choice_count = 0
    target = Fraction(12, 1)

    for counts in product(*ranges):
        low = list(base)
        for k, c in zip(keys, counts):
            low.extend([k] * c)
        req = []
        for r in atoms:
            ct = sum(1 for k in low if k % r == 0)
            req.append(max(0, r - ct) if ct > 0 else 0)
        penalty, upgrades = min_penalty(tuple(req))
        offset = frac_mass(low) - Fraction(len(low), cut) - penalty
        if best is None or offset > best[0]:
            best = (offset, dict(zip(keys, counts)), low, upgrades, penalty)
        choice_count += 1

    offset, best_counts, low, upgrades, penalty = best
    rem = (target - offset) * cut
    k_min = (rem.numerator + rem.denominator - 1) // rem.denominator
    m_below = Fraction(k_min - 1, cut) + offset
    m_at = Fraction(k_min, cut) + offset
    gap_below = target - m_below
    gap_at = target - m_at
    n_cut_below = (k_min - 1) - len(low) - len(upgrades)
    ks_below = low + list(upgrades) + [cut] * max(0, n_cut_below)
    defects_below = max_cofactor_defects(ks_below)

    return {
        "cut": cut,
        "choice_count": choice_count,
        "k_min": k_min,
        "mass_at_k_minus_1": m_below,
        "margin_at_k_minus_1": gap_below,
        "mass_at_k": m_at,
        "margin_at_k": gap_at,
        "offset": offset,
        "penalty": penalty,
        "best_low_counts": best_counts,
        "upgrades": dict(sorted(Counter(upgrades).items())),
        "witness_at_k_minus_1": dict(sorted(Counter(ks_below).items())),
        "witness_fits_k_minus_1": (n_cut_below >= 0),
        "defects_at_k_minus_1": defects_below,
    }


def verify_m6_w8_k771(errors):
    target = Fraction(12, 1)
    cut = 67
    atoms = (7, 11, 47)

    expected_caps = {59: 0, 60: 8, 61: 0, 62: 0, 63: 0, 64: 2, 65: 0, 66: 3}
    caps = {}
    for k in range(59, 67):
        e = 169 * k
        g = gcd((1 << e) - 1, 3 ** e - 1)
        caps[k] = parity_cap_unfiltered(e, g)
    caps_ok = require(caps == expected_caps, f"M6 w8 caps mismatch: {caps}", errors)

    low_caps = {2: 1, 42: 1, 47: 1, 60: 8, 64: 2, 66: 3}
    allow = solve_abstract_dp(cut, low_caps, atoms, allow_drop=True)
    forced = solve_abstract_dp(cut, low_caps, atoms, allow_drop=False)

    # Check K=769, K=770, K=771 explicitly
    m769 = Fraction(769, cut) + allow["offset"]
    m770 = Fraction(770, cut) + allow["offset"]
    m771 = Fraction(771, cut) + allow["offset"]
    g769 = target - m769
    g770 = target - m770
    g771 = target - m771

    ok_allow = (
        allow["choice_count"] == 864
        and allow["k_min"] == 771
        and m769 == Fraction(899209, 75040)
        and g769 == Fraction(1271, 75040)
        and m770 == Fraction(900329, 75040)
        and g770 == Fraction(151, 75040)
        and m771 == Fraction(901449, 75040)
        and g771 == Fraction(-969, 75040)
        and allow["defects_at_k_minus_1"] == {}
        and allow["witness_fits_k_minus_1"]
        and allow["witness_at_k_minus_1"] == {2: 1, 42: 1, 60: 8, 64: 2, 67: 752, 70: 6}
        and (m770 - m769) == Fraction(1, 67)
        and (m771 - m770) == Fraction(1, 67)
    )
    require(ok_allow, f"M6 w8 allow-drop K>=771 check failed: {allow}", errors)

    ok_forced = (
        forced["k_min"] == 784
        and (Fraction(769, cut) + forced["offset"]) == Fraction(457060349, 38795680)
        and (target - (Fraction(769, cut) + forced["offset"])) == Fraction(8487811, 38795680)
        and forced["margin_at_k_minus_1"] == Fraction(381251, 38795680)
        and forced["margin_at_k"] == Fraction(-197789, 38795680)
        and forced["defects_at_k_minus_1"] == {}
    )
    require(ok_forced, f"M6 w8 all-forced K>=784 check failed: {forced}", errors)

    return {
        "caps_ok": caps_ok,
        "allow_ok": ok_allow,
        "forced_ok": ok_forced,
        "low_choices_checked": allow["choice_count"],
        "k_min_allow_drop": allow["k_min"],
        "k_min_forced": forced["k_min"],
        "m769": frac_str(m769),
        "margin_769": frac_str(g769),
        "m770": frac_str(m770),
        "margin_770": frac_str(g770),
        "m771": frac_str(m771),
        "margin_771": frac_str(g771),
        "witness_770": {str(k): v for k, v in allow["witness_at_k_minus_1"].items()},
        "forced_mass_783": frac_str(forced["mass_at_k_minus_1"]),
        "forced_margin_783": frac_str(forced["margin_at_k_minus_1"]),
        "forced_margin_784": frac_str(forced["margin_at_k"]),
    }


def parse_wide_bounds_log(path):
    pat = re.compile(
        r"^q\s+(\d+)\s+width\s+(\d+)\s+K\s+(\d+)\s+deficit\s+(\d+)/(\d+)\s+cap\s+(\d+)\s+primitive>1\s+(\d+)$"
    )
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = pat.match(line.strip())
        if m:
            q = int(m.group(1))
            w = int(m.group(2))
            K = int(m.group(3))
            gap = Fraction(int(m.group(4)), int(m.group(5)))
            cap = int(m.group(6))
            prim = int(m.group(7))
            out[(w, q)] = {"K": K, "gap": gap, "cap": cap, "prim": prim}
    return out


def verify_w1024(repo_dir, errors):
    tail_dir = repo_dir.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave77", "review", "tail"
    )
    tsv_path = tail_dir.joinpath("capacity-1024.tsv")
    orig_path = tail_dir.joinpath("original.log")
    wide_log_path = tail_dir.joinpath("wide-bounds.log")

    require(tsv_path.is_file(), f"missing {tsv_path}", errors)
    require(orig_path.is_file(), f"missing {orig_path}", errors)
    require(wide_log_path.is_file(), f"missing {wide_log_path}", errors)
    if not (tsv_path.is_file() and orig_path.is_file() and wide_log_path.is_file()):
        return {"ok": False, "rows_verified": 0, "data": {}}

    qs = (5, 7, 11, 13, 17, 19)
    ts = (13, 18, 25, 59, 42, 41)
    low = {5: [], 7: [], 11: [], 13: [2, 42, 47], 17: [11, 24], 19: []}
    expected_w1024 = {5: 3297, 7: 5431, 11: 9941, 13: 12096, 17: 16559, 19: 18752}

    data = {}
    row_valid = True
    for line in tsv_path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) != 4:
            row_valid = False
            continue
        q, k, c, nz = (int(x) for x in parts)
        if (q, k) in data or c < 0 or nz not in (0, 1) or (nz == 0 and c != 0):
            row_valid = False
        data[(q, k)] = (c, nz)

    expected_universe = {(q, k) for q, t in zip(qs, ts) for k in range(t, t + 1024)}
    universe_ok = require(
        row_valid and len(data) == 6144 and set(data.keys()) == expected_universe,
        f"capacity-1024.tsv universe invalid: len={len(data)} valid={row_valid}",
        errors,
    )

    orig = json.loads(orig_path.read_text(encoding="utf-8"))
    wide_log = parse_wide_bounds_log(wide_log_path)

    w256_ok = True
    w512_ok = True
    w1024_ok = True
    w1024_bounds = {}
    w1024_margins = {}
    w1024_stats = {}

    for w in (256, 512, 1024):
        for q, t in zip(qs, ts):
            caps = [data[(q, k)][0] for k in range(t, t + w)]
            prims = [data[(q, k)][1] for k in range(t, t + w)]
            weights = low[q] + [k for k, c in enumerate(caps, t) for _ in range(c)]
            s = sum((Fraction(1, k) for k in weights), Fraction(0, 1))
            T = Fraction(q - 1, 1)
            if not (s < T):
                errors.append(f"finite slots sufficient at q={q} w={w}")
                if w == 256:
                    w256_ok = False
                elif w == 512:
                    w512_ok = False
                else:
                    w1024_ok = False
                continue
            r = (T - s) * (t + w)
            n = (r.numerator + r.denominator - 1) // r.denominator
            K = len(weights) + n
            gap = T - s - Fraction(n - 1, t + w)
            strict_ok = Fraction(0, 1) < gap <= Fraction(1, t + w)
            cap_sum = sum(caps)
            prim_sum = sum(prims)

            if w <= 512:
                match_orig = (
                    K == orig[f"w{w}_gp_prime_bounds"][str(q)]
                    and gap == Fraction(orig[f"w{w}_gp_prime_margins"][str(q)])
                    and cap_sum == orig["w512_stats"][str(q)][f"total_cap_{w}"]
                    and prim_sum == orig["w512_stats"][str(q)][f"prim_gt1_{w}"]
                )
                wl = wide_log.get((w, q))
                match_wl = (
                    wl is not None
                    and K == wl["K"]
                    and gap == wl["gap"]
                    and cap_sum == wl["cap"]
                    and prim_sum == wl["prim"]
                )
                if not (strict_ok and match_orig and match_wl):
                    if w == 256:
                        w256_ok = False
                    else:
                        w512_ok = False
                    errors.append(f"w{w} mismatch at q={q}")
            else:
                wl = wide_log.get((w, q))
                match_wl = (
                    wl is not None
                    and K == wl["K"]
                    and K == expected_w1024[q]
                    and gap == wl["gap"]
                    and cap_sum == wl["cap"]
                    and prim_sum == wl["prim"]
                )
                if not (strict_ok and match_wl):
                    w1024_ok = False
                    errors.append(f"w1024 mismatch at q={q}")
                w1024_bounds[str(q)] = K
                w1024_margins[str(q)] = frac_str(gap)
                w1024_stats[str(q)] = {"cap": cap_sum, "prim_gt1": prim_sum}

    # Exact 13 boundary full-power GCD recomputations (matching Wave 78 T06 set)
    spot_pairs = []
    for q, t in ((5, 13), (7, 18), (11, 25)):
        for k in range(t, t + 3):
            spot_pairs.append((q, k))
    for q, t in zip(qs, ts):
        for k in range(t, t + 1024):
            if data[(q, k)][0] > 0:
                if q * q * k <= 25000:
                    spot_pairs.append((q, k))
                break
    seen = set()
    unique_spots = []
    for pair in spot_pairs:
        if pair not in seen:
            seen.add(pair)
            unique_spots.append(pair)

    spot_ok = True
    spot_checked = 0
    for q, k in unique_spots:
        e = q * q * k
        c, nz = exact_prim_and_cap(e)
        if (c, nz) != data[(q, k)]:
            spot_ok = False
            errors.append(f"spot mismatch q={q} k={k}: got {(c, nz)} vs tsv {data[(q, k)]}")
        spot_checked += 1

    require(spot_ok and spot_checked == 13, f"expected 13 boundary GCDs, got {spot_checked}", errors)

    return {
        "row_universe_ok": universe_ok,
        "w256_match_ok": w256_ok,
        "w512_match_ok": w512_ok,
        "w1024_match_ok": w1024_ok,
        "boundary_spot_ok": spot_ok,
        "boundary_spot_count": spot_checked,
        "rows_verified": len(data),
        "w1024_bounds": w1024_bounds,
        "w1024_margins": w1024_margins,
        "w1024_stats": w1024_stats,
        "data": data,
    }


def verify_w79_tightening(tsv_data, errors):
    """NEW Wave 79: test width-8 primitive, width-16 unfiltered & primitive, and width-32 trivial bounds."""
    target = Fraction(12, 1)

    # 1. Width-8 primitive caps (from capacity-1024.tsv: only k=60 has cap=1)
    w8_prim_caps = {k: tsv_data[(13, k)][0] for k in range(59, 67)}
    w8_prim_nonzero = {k: v for k, v in w8_prim_caps.items() if v > 0}
    w8_prim_low = {2: 1, 42: 1, 47: 1}
    for k, v in w8_prim_nonzero.items():
        w8_prim_low[k] = v
    w8_prim = solve_abstract_dp(67, w8_prim_low, (7, 47), allow_drop=True)
    w8_prim_forced = solve_abstract_dp(67, w8_prim_low, (7, 47), allow_drop=False)

    w8_prim_ok = (
        w8_prim_nonzero == {60: 1}
        and w8_prim["k_min"] == 772
        and w8_prim["mass_at_k_minus_1"] == Fraction(337661, 28140)
        and w8_prim["margin_at_k_minus_1"] == Fraction(19, 28140)
        and w8_prim["margin_at_k"] == Fraction(-401, 28140)
        and w8_prim_forced["k_min"] == 784
        and w8_prim_forced["margin_at_k_minus_1"] == Fraction(16433, 1322580)
    )
    require(w8_prim_ok, f"W79 w8 primitive tightening mismatch: {w8_prim}", errors)

    # 2. Width-16 unfiltered parity_cap (cut=75)
    w16_par_caps = {}
    for k in range(59, 75):
        e = 169 * k
        g = gcd((1 << e) - 1, 3 ** e - 1)
        w16_par_caps[k] = parity_cap_unfiltered(e, g)
    w16_par_nonzero = {k: v for k, v in w16_par_caps.items() if v > 0}
    exp_w16_par = {60: 8, 64: 2, 66: 3, 68: 2, 69: 1, 70: 4, 72: 9}
    w16_par_caps_ok = require(w16_par_nonzero == exp_w16_par, f"w16 par caps mismatch: {w16_par_nonzero}", errors)

    # Exact lower-bound proof that keeping 47, 68, or 69 is strictly suboptimal even with max merging with 7,11
    gain47 = Fraction(1, 47) - Fraction(1, 75)
    lb_cost47 = 46 * (Fraction(1, 75) - Fraction(1, 94)) - 8 * (Fraction(1, 75) - Fraction(1, 77))
    gain69 = Fraction(1, 69) - Fraction(1, 75)
    lb_cost69 = 22 * (Fraction(1, 75) - Fraction(1, 92)) - 8 * (Fraction(1, 75) - Fraction(1, 77))
    gain68 = 2 * (Fraction(1, 68) - Fraction(1, 75))
    lb_cost68 = 15 * (Fraction(1, 75) - Fraction(1, 85)) - 8 * (Fraction(1, 75) - Fraction(1, 77))
    drop_proofs_ok = (gain47 < lb_cost47) and (gain69 < lb_cost69) and (gain68 < lb_cost68)
    require(drop_proofs_ok, "w16 unfiltered drop proofs for 47/68/69 failed", errors)

    # Exact DP over all 2*4*5 = 40 choices of (n42, n66, n70) with fixed base {2:1, 60:8, 64:2, 72:9}
    base_w16 = [2] + [60] * 8 + [64] * 2 + [72] * 9
    w16_unfilt = solve_abstract_dp(
        75, {42: 1, 66: 3, 70: 4}, (7, 11), allow_drop=True, fixed_base=base_w16
    )
    w16_unfilt_ok = (
        w16_par_caps_ok
        and drop_proofs_ok
        and w16_unfilt["choice_count"] == 40
        and w16_unfilt["k_min"] == 860
        and w16_unfilt["mass_at_k_minus_1"] == Fraction(316621, 26400)
        and w16_unfilt["margin_at_k_minus_1"] == Fraction(179, 26400)
        and w16_unfilt["margin_at_k"] == Fraction(-173, 26400)
        and w16_unfilt["defects_at_k_minus_1"] == {}
        and w16_unfilt["witness_fits_k_minus_1"]
    )
    require(w16_unfilt_ok, f"W79 w16 unfiltered tightening mismatch: {w16_unfilt}", errors)

    # 3. Width-16 primitive caps (from capacity-1024.tsv: {60:1, 72:1})
    w16_prim_caps = {k: tsv_data[(13, k)][0] for k in range(59, 75)}
    w16_prim_nonzero = {k: v for k, v in w16_prim_caps.items() if v > 0}
    w16_prim_low = {2: 1, 42: 1, 47: 1}
    for k, v in w16_prim_nonzero.items():
        w16_prim_low[k] = v
    w16_prim = solve_abstract_dp(75, w16_prim_low, (7, 47), allow_drop=True)
    w16_prim_forced = solve_abstract_dp(75, w16_prim_low, (7, 47), allow_drop=False)
    w16_prim_ok = (
        w16_prim_nonzero == {60: 1, 72: 1}
        and w16_prim["k_min"] == 863
        and w16_prim["mass_at_k_minus_1"] == Fraction(1662131, 138600)
        and w16_prim["margin_at_k_minus_1"] == Fraction(1069, 138600)
        and w16_prim["margin_at_k"] == Fraction(-779, 138600)
        and w16_prim_forced["k_min"] == 872
        and w16_prim_forced["margin_at_k_minus_1"] == Fraction(24371, 6514200)
    )
    require(w16_prim_ok, f"W79 w16 primitive tightening mismatch: {w16_prim}", errors)

    # 4. Width-32 trivial mass bounds (unfiltered parity_cap and primitive cap, cut=91)
    w32_par_slots = []
    for k in range(59, 91):
        e = 169 * k
        g = gcd((1 << e) - 1, 3 ** e - 1)
        c = parity_cap_unfiltered(e, g)
        w32_par_slots.extend([k] * c)
    ws32_par = [2, 42, 47] + w32_par_slots
    s32_par = frac_mass(ws32_par)
    r32_par = (target - s32_par) * 91
    n32_par = (r32_par.numerator + r32_par.denominator - 1) // r32_par.denominator
    k32_par = len(ws32_par) + n32_par
    gap32_par = target - s32_par - Fraction(n32_par - 1, 91)

    w32_prim_slots = [k for k in range(59, 91) for _ in range(tsv_data[(13, k)][0])]
    ws32_prim = [2, 42, 47] + w32_prim_slots
    s32_prim = frac_mass(ws32_prim)
    r32_prim = (target - s32_prim) * 91
    n32_prim = (r32_prim.numerator + r32_prim.denominator - 1) // r32_prim.denominator
    k32_prim = len(ws32_prim) + n32_prim
    gap32_prim = target - s32_prim - Fraction(n32_prim - 1, 91)

    w32_ok = (k32_par == 1032 and k32_prim == 1045 and Fraction(0, 1) < gap32_par <= Fraction(1, 91) and Fraction(0, 1) < gap32_prim <= Fraction(1, 91))
    require(w32_ok, f"W79 w32 trivial bounds mismatch: par={k32_par} prim={k32_prim}", errors)

    return {
        "w8_prim_ok": w8_prim_ok,
        "w16_unfilt_ok": w16_unfilt_ok,
        "w16_prim_ok": w16_prim_ok,
        "w32_ok": w32_ok,
        "w8_primitive": {
            "cut": 67,
            "k_min_allow_drop": w8_prim["k_min"],
            "mass_at_k_minus_1": frac_str(w8_prim["mass_at_k_minus_1"]),
            "margin_at_k_minus_1": frac_str(w8_prim["margin_at_k_minus_1"]),
            "margin_at_k": frac_str(w8_prim["margin_at_k"]),
            "k_min_forced": w8_prim_forced["k_min"],
            "defects_at_k_minus_1": w8_prim["defects_at_k_minus_1"],
        },
        "w16_unfiltered": {
            "cut": 75,
            "k_min_allow_drop": w16_unfilt["k_min"],
            "mass_at_k_minus_1": frac_str(w16_unfilt["mass_at_k_minus_1"]),
            "margin_at_k_minus_1": frac_str(w16_unfilt["margin_at_k_minus_1"]),
            "margin_at_k": frac_str(w16_unfilt["margin_at_k"]),
            "defects_at_k_minus_1": w16_unfilt["defects_at_k_minus_1"],
            "drop_proofs_ok": drop_proofs_ok,
            "witness_at_k_minus_1": {str(k): v for k, v in w16_unfilt["witness_at_k_minus_1"].items()},
        },
        "w16_primitive": {
            "cut": 75,
            "k_min_allow_drop": w16_prim["k_min"],
            "mass_at_k_minus_1": frac_str(w16_prim["mass_at_k_minus_1"]),
            "margin_at_k_minus_1": frac_str(w16_prim["margin_at_k_minus_1"]),
            "margin_at_k": frac_str(w16_prim["margin_at_k"]),
            "k_min_forced": w16_prim_forced["k_min"],
            "defects_at_k_minus_1": w16_prim["defects_at_k_minus_1"],
        },
        "w32_trivial": {
            "cut": 91,
            "unfiltered_k_min": k32_par,
            "unfiltered_margin": frac_str(gap32_par),
            "primitive_k_min": k32_prim,
            "primitive_margin": frac_str(gap32_prim),
        },
    }


def main():
    t0 = time.monotonic_ns()
    errors = []
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
    script_path = Path(__file__).resolve()

    ast_ok, ast_counts = check_ast_0_0_0(script_path, errors)
    m6_w8 = verify_m6_w8_k771(errors)
    w1024 = verify_w1024(repo_dir, errors)
    w79 = verify_w79_tightening(w1024["data"], errors) if w1024.get("row_universe_ok") else {}

    checks = {
        "ast_0_0_0": ast_ok,
        "m6_k771_verified_exact": (
            m6_w8.get("caps_ok", False)
            and m6_w8.get("allow_ok", False)
            and m6_w8.get("forced_ok", False)
        ),
        "m6_w8_parity_caps_exact": m6_w8.get("caps_ok", False),
        "m6_w8_864_low_choices": (m6_w8.get("low_choices_checked", 0) == 864),
        "m6_w8_forced_k784_exact": m6_w8.get("forced_ok", False),
        "capacity_1024_6144_verified": (
            w1024.get("row_universe_ok", False)
            and w1024.get("w256_match_ok", False)
            and w1024.get("w512_match_ok", False)
            and w1024.get("w1024_match_ok", False)
            and w1024.get("boundary_spot_ok", False)
        ),
        "capacity_1024_boundary_13_gcds_exact": (
            w1024.get("boundary_spot_ok", False)
            and w1024.get("boundary_spot_count", 0) == 13
        ),
        "w79_w8_primitive_k772_exact": w79.get("w8_prim_ok", False),
        "w79_w16_unfiltered_k860_exact": w79.get("w16_unfilt_ok", False),
        "w79_w16_primitive_k863_exact": w79.get("w16_prim_ok", False),
        "w79_w32_trivial_bounds_exact": w79.get("w32_ok", False),
    }

    all_pass = (len(errors) == 0) and all(checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T05",
        "status": "PASS" if all_pass else "FAIL",
        "skipped": [],
        "errors": errors,
        "m6_abstract_bound": m6_w8.get("k_min_allow_drop", 0),
        "capacity_rows_verified": w1024.get("rows_verified", 0),
        "boundary_gcds_verified": w1024.get("boundary_spot_count", 0),
        "checks": checks,
        "ast_counts": ast_counts,
        "repo_dir": str(repo_dir),
        "elapsed_ms": elapsed_ms,
        "m6_w8_summary": {
            "low_choices_checked": m6_w8.get("low_choices_checked", 0),
            "k_min_allow_drop": m6_w8.get("k_min_allow_drop", 0),
            "k_min_forced": m6_w8.get("k_min_forced", 0),
            "mass_at_769": m6_w8.get("m769", ""),
            "margin_at_769": m6_w8.get("margin_769", ""),
            "mass_at_770": m6_w8.get("m770", ""),
            "margin_at_770": m6_w8.get("margin_770", ""),
            "mass_at_771": m6_w8.get("m771", ""),
            "margin_at_771": m6_w8.get("margin_771", ""),
            "witness_at_770": m6_w8.get("witness_770", {}),
            "forced_mass_at_783": m6_w8.get("forced_mass_783", ""),
            "forced_margin_at_783": m6_w8.get("forced_margin_783", ""),
            "forced_margin_at_784": m6_w8.get("forced_margin_784", ""),
        },
        "w79_tightening": {
            "w8_primitive": w79.get("w8_primitive", {}),
            "w16_unfiltered": w79.get("w16_unfiltered", {}),
            "w16_primitive": w79.get("w16_primitive", {}),
            "w32_trivial": w79.get("w32_trivial", {}),
        },
        "w1024_summary": {
            "rows_verified": w1024.get("rows_verified", 0),
            "boundary_spot_count": w1024.get("boundary_spot_count", 0),
            "bounds": w1024.get("w1024_bounds", {}),
            "margins": w1024.get("w1024_margins", {}),
            "stats": w1024.get("w1024_stats", {}),
        },
    }
    print(json.dumps(out, sort_keys=True))
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
