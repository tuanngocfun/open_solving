#!/usr/bin/env python3
"""Wave 81 Track 6: M6 Primitive Width-64 1,412 Exact Verification
& Superadditive Tightening Audit + width-1024 Verification.

Strict requirements:
- Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w80)
- Fail-closed (explicit checks, non-zero exit on error)
- AST 0/0/0: 0 float literals, 0 assert statements, 0 ast.Div operators
- Emits EXACTLY ONE JSON object line on stdout
"""
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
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


def frac_str(f):
    return f"{f.numerator}/{f.denominator}"


def ceil_mult(cut, d):
    return ((cut + d - 1) // d) * d


@lru_cache(maxsize=None)
def unit_penalty(cut, d):
    return Fraction(1, cut) - Fraction(1, ceil_mult(cut, d))


def ub_from_offset(offset, cut):
    target = Fraction(12, 1)
    rem = (target - offset) * cut
    k_min = (rem.numerator + rem.denominator - 1) // rem.denominator
    m_below = target - offset - Fraction(k_min - 1, cut)
    m_at = target - offset - Fraction(k_min, cut)
    return k_min, m_below, m_at


def build_caps(width, primitive, tsv_data):
    out = {2: 1, 42: 1, 47: 1}
    for k in range(59, 59 + width):
        if primitive:
            n = tsv_data[(13, k)][0]
        else:
            e = 169 * k
            g = gcd((1 << e) - 1, 3 ** e - 1)
            n = parity_cap_unfiltered(e, g)
        if n > 0:
            out[k] = n
    return out


def verify_superadditivity(cut, atoms):
    """Exact proof that any tail slot divisible by >=2 atoms from `atoms`
    is at least as expensive as separate single-atom tail slots.
    """
    unit_pen = {r: unit_penalty(cut, r) for r in atoms}
    pairs_ok = True
    worst_pair_margin = None
    worst_pair = None
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            p = atoms[i]
            q = atoms[j]
            cpq = unit_penalty(cut, lcm(p, q))
            margin = cpq - (unit_pen[p] + unit_pen[q])
            if margin < Fraction(0, 1):
                pairs_ok = False
            if worst_pair_margin is None or margin < worst_pair_margin:
                worst_pair_margin = margin
                worst_pair = (p, q)
    sorted_atoms = sorted(atoms)
    min_triple_prod = sorted_atoms[0] * sorted_atoms[1] * sorted_atoms[2]
    lb_triple = Fraction(1, cut) - Fraction(1, min_triple_prod)
    sum_all_unit_pen = sum(unit_pen.values(), Fraction(0, 1))
    triples_ok = (lb_triple >= sum_all_unit_pen)
    return {
        "ok": (pairs_ok and triples_ok),
        "pairs_ok": pairs_ok,
        "triples_ok": triples_ok,
        "worst_pair": list(worst_pair) if worst_pair else [],
        "worst_pair_margin": frac_str(worst_pair_margin) if worst_pair_margin is not None else "",
        "min_triple_prod": min_triple_prod,
        "triple_cost_lb": frac_str(lb_triple),
        "sum_all_unit_pen": frac_str(sum_all_unit_pen),
        "unit_pen": unit_pen,
    }


@lru_cache(maxsize=None)
def is_safe_subset(cut, atoms):
    for n in range(2, len(atoms) + 1):
        for s in combinations(atoms, n):
            l_val = 1
            for a in s:
                l_val = lcm(l_val, a)
            if unit_penalty(cut, l_val) < sum((unit_penalty(cut, a) for a in s), Fraction(0, 1)):
                return False
    return True


@lru_cache(maxsize=None)
def feasible_subsets(cut, atoms):
    return tuple(
        s
        for n in range(len(atoms) + 1)
        for s in combinations(atoms, n)
        if is_safe_subset(cut, s)
    )


def power_extension_exact(cut, caps):
    """Exact council-style enumeration over all low-slot subsets and all safe
    distinct-prime-power atom subsets using exact Fraction arithmetic.
    """
    fp = {k: prime_powers(k) for k in caps}
    keys = tuple(sorted(caps))
    best = None
    choices = 0
    for cc in product(*(range(caps[k] + 1) for k in keys)):
        choices += 1
        lc = {k: c for k, c in zip(keys, cc) if c > 0}
        max_pow = {}
        for k in lc:
            for p, pw in fp[k].items():
                if pw > max_pow.get(p, 0):
                    max_pow[p] = pw
        demand = {}
        for p, d in max_pow.items():
            ct = sum(c for k, c in lc.items() if k % d == 0)
            if ct < p:
                hd = unit_penalty(cut, d)
                if hd > Fraction(0, 1):
                    demand[d] = (p - ct) * hd
        if demand:
            feas = feasible_subsets(cut, tuple(sorted(demand)))
            debit = Fraction(0, 1)
            for s in feas:
                val = sum((demand[d] for d in s), Fraction(0, 1))
                if val > debit:
                    debit = val
        else:
            debit = Fraction(0, 1)
        raw_off = sum(
            (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
            Fraction(0, 1),
        )
        off = raw_off - debit
        if best is None or off > best[0]:
            best = (off, lc, debit)
    k_min, m_below, m_at = ub_from_offset(best[0], cut)
    return {
        "cut": cut,
        "choices": choices,
        "k_min": k_min,
        "margin_at_k_minus_1": frac_str(m_below),
        "margin_at_k": frac_str(m_at),
        "best_offset": frac_str(best[0]),
        "best_debit": frac_str(best[2]),
        "best_low": [k for k, c in sorted(best[1].items()) for _ in range(c)],
    }


def verify_w32(tsv_data, errors):
    """Independently verify W32 unfiltered exact 1,035 (0-defect witness at 1,034)
    and W32 primitive 1,046 (power extension over 256 choices).
    """
    cut = 91
    atoms_u = (11, 17, 19, 23, 41, 43, 47)
    sa_u = verify_superadditivity(cut, atoms_u)
    require(sa_u["ok"], f"W32 unfilt superadditivity failed: {sa_u}", errors)
    up_u = sa_u["unit_pen"]

    cp_u = build_caps(32, False, tsv_data)
    var_u = {k: c for k, c in cp_u.items() if any(k % r == 0 for r in atoms_u)}
    fix_u = {k: c for k, c in cp_u.items() if k not in var_u}
    best_u = None
    choices_u = 0
    for cc in product(*(range(c + 1) for c in var_u.values())):
        choices_u += 1
        lc = dict(fix_u)
        lc.update(zip(var_u, cc))
        pen = Fraction(0, 1)
        reqs = {}
        for r in atoms_u:
            ct = sum(c for k, c in lc.items() if k % r == 0)
            req = max(0, r - ct) if ct else 0
            if req > 0:
                reqs[r] = req
                pen = pen + req * up_u[r]
        off = sum(
            (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
            Fraction(0, 1),
        ) - pen
        if best_u is None or off > best_u[0]:
            best_u = (off, lc, reqs, pen)
    k_u, m_u_b, m_u_a = ub_from_offset(best_u[0], cut)
    low_list = [k for k, c in sorted(best_u[1].items()) for _ in range(c)]
    upg_list = [ceil_mult(cut, r) for r, req in sorted(best_u[2].items()) for _ in range(req)]
    n_cut = (k_u - 1) - len(low_list) - len(upg_list)
    wit_ks = low_list + upg_list + [cut] * max(0, n_cut)
    defects = max_cofactor_defects(wit_ks) if n_cut >= 0 else {"fit_error": [0, n_cut, 0]}
    w32_u_ok = (
        choices_u == 10368
        and k_u == 1035
        and m_u_b == Fraction(241877, 33153120)
        and n_cut >= 0
        and defects == {}
    )
    require(w32_u_ok, f"W32 unfilt 1035 mismatch: choices={choices_u} K={k_u} m={frac_str(m_u_b)}", errors)

    cp_p = build_caps(32, True, tsv_data)
    pe_p = power_extension_exact(cut, cp_p)
    w32_p_ok = (
        pe_p["choices"] == 256
        and pe_p["k_min"] == 1046
        and pe_p["margin_at_k_minus_1"] == "77069/9129120"
    )
    require(w32_p_ok, f"W32 prim 1046 mismatch: {pe_p}", errors)

    return {
        "ok": (w32_u_ok and w32_p_ok),
        "unfilt": {
            "ok": w32_u_ok,
            "choices": choices_u,
            "k_min": k_u,
            "margin_at_k_minus_1": frac_str(m_u_b),
            "margin_at_k": frac_str(m_u_a),
            "witness_fits": (n_cut >= 0),
            "witness_defects_at_k_minus_1": defects,
            "witness_at_k_minus_1": {str(k): v for k, v in sorted(Counter(wit_ks).items())},
        },
        "prim": {
            "ok": w32_p_ok,
            "power_extension": pe_p,
        },
    }


def verify_w64_and_tightening(tsv_data, errors):
    """Verify W64 unfiltered 1,372 and NEW W64 primitive 1,412 (deficit 16741/16789500
    at K=1,411 across 8,192 choices), plus test extra atoms/power-relaxation ceiling.
    """
    cut = 123
    # 1. Unfiltered (baseline W80 atoms)
    atoms_u = (13, 17, 19, 23, 29, 43, 47, 53)
    sa_u = verify_superadditivity(cut, atoms_u)
    require(sa_u["ok"], f"W64 unfilt superadditivity failed: {sa_u}", errors)
    cp_u = build_caps(64, False, tsv_data)
    shared_u = [k for k in cp_u if sum(1 for r in atoms_u if k % r == 0) > 1]
    require(len(shared_u) == 0, f"W64 unfilt atoms share keys: {shared_u}", errors)

    tot_u_off = sum(
        (
            c * (Fraction(1, k) - Fraction(1, cut))
            for k, c in cp_u.items()
            if not any(k % r == 0 for r in atoms_u)
        ),
        Fraction(0, 1),
    )
    for r in atoms_u:
        ks = [k for k in sorted(cp_u) if k % r == 0]
        best_r = None
        for cc in product(*(range(cp_u[k] + 1) for k in ks)):
            ct = sum(cc)
            req = max(0, r - ct) if ct else 0
            val = sum(
                (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in zip(ks, cc)),
                Fraction(0, 1),
            ) - req * sa_u["unit_pen"][r]
            if best_r is None or val > best_r[0]:
                best_r = (val, dict(zip(ks, cc)), req)
        tot_u_off = tot_u_off + best_r[0]
    k_u, m_u_b, m_u_a = ub_from_offset(tot_u_off, cut)
    w64_u_ok = (k_u == 1372 and m_u_b == Fraction(44145161, 10936400475))
    require(w64_u_ok, f"W64 unfilt mismatch: K={k_u} m={frac_str(m_u_b)}", errors)

    # 1b. Tightening check for W64 unfiltered: add prime powers 25 (p=5, k=100) and 121 (p=11, k=121)
    atoms_u_ext = (13, 17, 19, 23, 25, 29, 43, 47, 53, 121)
    sa_u_ext_ok = is_safe_subset(cut, atoms_u_ext)
    # Pairwise disjointness on cp_u keys
    ext_disjoint_ok = all(sum(1 for a in atoms_u_ext if k % a == 0) <= 1 for k in cp_u)
    k_u_ext = k_u
    m_u_ext_b = m_u_b
    if sa_u_ext_ok and ext_disjoint_ok:
        atom_prime = {13: 13, 17: 17, 19: 19, 23: 23, 25: 5, 29: 29, 43: 43, 47: 47, 53: 53, 121: 11}
        off_ext = sum(
            (
                c * (Fraction(1, k) - Fraction(1, cut))
                for k, c in cp_u.items()
                if not any(k % a == 0 for a in atoms_u_ext)
            ),
            Fraction(0, 1),
        )
        for a in atoms_u_ext:
            p = atom_prime[a]
            ks = [k for k in sorted(cp_u) if k % a == 0]
            ha = unit_penalty(cut, a)
            best_a = max(
                sum((c * (Fraction(1, k) - Fraction(1, cut)) for k, c in zip(ks, cc)), Fraction(0, 1))
                - (max(0, p - sum(cc)) if sum(cc) else 0) * ha
                for cc in product(*(range(cp_u[k] + 1) for k in ks))
            )
            off_ext = off_ext + best_a
        k_u_ext, m_u_ext_b, _ = ub_from_offset(off_ext, cut)

    # 2. Primitive: exact 8,192-choice power extension -> K = 1,412
    cp_p = build_caps(64, True, tsv_data)
    pe_p = power_extension_exact(cut, cp_p)
    w64_p_ok = (
        len(cp_p) == 13
        and set(cp_p.values()) == {1}
        and pe_p["choices"] == 8192
        and pe_p["k_min"] == 1412
        and pe_p["margin_at_k_minus_1"] == "16741/16789500"
        and pe_p["best_offset"] == "8855759/16789500"
        and pe_p["best_debit"] == "18181/2798250"
        and pe_p["best_low"] == [2, 42, 60, 72, 78, 82, 100, 104]
    )
    require(w64_p_ok, f"W64 prim 1412 mismatch: {pe_p}", errors)

    # 2b. Ceiling check for W64 primitive: even ignoring superadditivity completely
    # (summing all prime-power unit penalties), K cannot exceed 1,412.
    fp_p = {k: prime_powers(k) for k in cp_p}
    keys_p = tuple(sorted(cp_p))
    best_no_sa = None
    for flags in product((0, 1), repeat=len(keys_p)):
        low = tuple(k for k, f in zip(keys_p, flags) if f)
        max_pow = {}
        for k in low:
            for p, pw in fp_p[k].items():
                if pw > max_pow.get(p, 0):
                    max_pow[p] = pw
        dem = sum(
            (max(0, p - sum(1 for k in low if k % d == 0)) * unit_penalty(cut, d) for p, d in max_pow.items()),
            Fraction(0, 1),
        )
        off = sum((Fraction(1, k) - Fraction(1, cut) for k in low), Fraction(0, 1)) - dem
        if best_no_sa is None or off > best_no_sa[0]:
            best_no_sa = (off, low, dem)
    k_p_ceiling, m_p_ceiling, _ = ub_from_offset(best_no_sa[0], cut)
    ceiling_ok = (k_p_ceiling == 1412)
    require(ceiling_ok, f"W64 prim non-SA ceiling unexpected: K={k_p_ceiling}", errors)

    return {
        "ok": (w64_u_ok and w64_p_ok and ceiling_ok),
        "cut": cut,
        "unfilt": {
            "ok": w64_u_ok,
            "k_min": k_u,
            "margin_at_k_minus_1": frac_str(m_u_b),
            "margin_at_k": frac_str(m_u_a),
            "atoms": list(atoms_u),
            "ext_atoms": list(atoms_u_ext),
            "ext_superadditive_ok": sa_u_ext_ok,
            "ext_disjoint_ok": ext_disjoint_ok,
            "ext_k_min": k_u_ext,
            "ext_margin_at_k_minus_1": frac_str(m_u_ext_b),
        },
        "prim": {
            "ok": w64_p_ok,
            "power_extension": pe_p,
            "non_superadditive_ceiling_k": k_p_ceiling,
            "non_superadditive_ceiling_margin_at_k_minus_1": frac_str(m_p_ceiling),
            "non_superadditive_ceiling_ok": ceiling_ok,
        },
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

    return {
        "row_universe_ok": universe_ok,
        "w256_match_ok": w256_ok,
        "w512_match_ok": w512_ok,
        "w1024_match_ok": w1024_ok,
        "rows_verified": len(data),
        "data": data,
    }


def main():
    t0 = time.monotonic_ns()
    errors = []
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    script_path = Path(__file__).resolve()

    ast_ok, ast_counts = check_ast_0_0_0(script_path, errors)
    w1024 = verify_w1024(repo_dir, errors)
    w32 = verify_w32(w1024["data"], errors) if w1024.get("row_universe_ok") else {}
    w64 = verify_w64_and_tightening(w1024["data"], errors) if w1024.get("row_universe_ok") else {}

    cap_ok = (
        w1024.get("row_universe_ok", False)
        and w1024.get("w256_match_ok", False)
        and w1024.get("w512_match_ok", False)
        and w1024.get("w1024_match_ok", False)
    )

    checks = {
        "ast_0_0_0": ast_ok,
        "m6_w32_1035_1046_verified": w32.get("ok", False),
        "m6_w64_unfiltered_1372_verified": w64.get("unfilt", {}).get("ok", False),
        "m6_w64_primitive_1412_verified": w64.get("prim", {}).get("ok", False),
        "m6_w64_primitive_non_sa_ceiling_1412": w64.get("prim", {}).get("non_superadditive_ceiling_ok", False),
        "capacity_1024_6144_verified": cap_ok,
    }

    all_pass = (len(errors) == 0) and all(checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T06",
        "status": "PASS" if all_pass else "FAIL",
        "skipped": [],
        "errors": errors,
        "m6_w32_unfiltered_bound": w32.get("unfilt", {}).get("k_min", 0),
        "m6_w32_primitive_bound": w32.get("prim", {}).get("power_extension", {}).get("k_min", 0),
        "m6_w64_unfiltered_bound": w64.get("unfilt", {}).get("ext_k_min", 0),
        "m6_w64_primitive_bound": w64.get("prim", {}).get("power_extension", {}).get("k_min", 0),
        "w64_1411_deficit": w64.get("prim", {}).get("power_extension", {}).get("margin_at_k_minus_1", ""),
        "capacity_rows_verified": w1024.get("rows_verified", 0),
        "checks": checks,
        "ast_counts": ast_counts,
        "repo_dir": str(repo_dir),
        "elapsed_ms": elapsed_ms,
        "w32_summary": w32,
        "w64_summary": w64,
    }
    print(json.dumps(out, sort_keys=True))
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
