#!/usr/bin/env python3
"""Wave 80 Track 6: M6 Width-32 Penalty Relaxation (1,034 / 1,046) Independent Audit
& Exact Superadditive Tightening (W32 -> 1,035 exact; W64 -> 1,372 / 1,411) + width-1024 Verification.

Strict requirements:
- Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w80)
- Fail-closed (explicit checks, non-zero exit on error)
- AST 0/0/0: 0 float literals, 0 assert statements, 0 ast.Div operators
- Emits EXACTLY ONE JSON object line on stdout
"""
import ast
from collections import Counter
from fractions import Fraction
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


def frac_str(f):
    return f"{f.numerator}/{f.denominator}"


def ceil_mult(cut, d):
    return ((cut + d - 1) // d) * d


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
    """Exact proof that any tail slot divisible by >=2 primes from `atoms`
    is strictly more expensive than separate single-prime tail slots.
    """
    unit_pen = {r: Fraction(1, cut) - Fraction(1, ceil_mult(cut, r)) for r in atoms}
    pairs_ok = True
    worst_pair_margin = None
    worst_pair = None
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            p = atoms[i]
            q = atoms[j]
            cpq = Fraction(1, cut) - Fraction(1, ceil_mult(cut, lcm(p, q)))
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


def verify_w8_w16_council(tsv_data, errors):
    """Independently verify Wave 79 Council width-8 (771/772) and width-16 (860/863)."""
    results = {}
    for width, primitive, exp_k, exp_margin in (
        (8, False, 771, Fraction(151, 75040)),
        (8, True, 772, Fraction(19, 28140)),
        (16, False, 860, Fraction(179, 26400)),
        (16, True, 863, Fraction(1069, 138600)),
    ):
        cut = 59 + width
        cp = build_caps(width, primitive, tsv_data)
        bad = {k: r for k, r in ((47, 47), (68, 17), (69, 23)) if k in cp}
        total_bad_gain = sum(
            (cp[k] * (Fraction(1, k) - Fraction(1, cut)) for k in bad),
            Fraction(0, 1),
        )
        single_penalties = {
            k: (r - cp[k]) * (Fraction(1, cut) - Fraction(1, ceil_mult(cut, r)))
            for k, r in bad.items()
        }
        replacement_pen = 16 * (Fraction(1, cut) - Fraction(1, 77))
        drop_ok = total_bad_gain < min(single_penalties.values()) - replacement_pen
        require(drop_ok, f"drop comparison failed w={width} prim={primitive}", errors)

        cp_clean = {k: c for k, c in cp.items() if k not in bad}
        var = {k: c for k, c in cp_clean.items() if k % 7 == 0 or k % 11 == 0}
        fixed = {k: c for k, c in cp_clean.items() if k not in var}
        best = None
        for cc in product(*(range(c + 1) for c in var.values())):
            lc = dict(fixed)
            lc.update(zip(var, cc))
            ct7 = sum(c for k, c in lc.items() if k % 7 == 0)
            ct11 = sum(c for k, c in lc.items() if k % 11 == 0)
            r7 = max(0, 7 - ct7) if ct7 else 0
            r11 = max(0, 11 - ct11) if ct11 else 0
            pen = r11 * (Fraction(1, cut) - Fraction(1, 77)) + max(0, r7 - r11) * (
                Fraction(1, cut) - Fraction(1, ceil_mult(cut, 7))
            )
            off = sum(
                (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
                Fraction(0, 1),
            ) - pen
            if best is None or off > best[0]:
                best = (off, lc, r7, r11, pen)

        k_min, m_below, m_at = ub_from_offset(best[0], cut)
        ok = drop_ok and (k_min == exp_k) and (m_below == exp_margin)
        require(
            ok,
            f"w={width} prim={primitive} mismatch: K={k_min} margin={frac_str(m_below)}",
            errors,
        )
        key = f"w{width}_{'prim' if primitive else 'unfilt'}"
        results[key] = {
            "ok": ok,
            "cut": cut,
            "k_min": k_min,
            "margin_at_k_minus_1": frac_str(m_below),
            "margin_at_k": frac_str(m_at),
            "drop_proof_ok": drop_ok,
        }
    return results


def verify_w32_council_and_w80(tsv_data, errors):
    """Verify Wave 79 Council width-32 (1,034 / 1,046) via max-single-prime penalty,
    then tighten width-32 unfiltered to EXACT 1,035 (0-defect witness at 1,034) via
    exact superadditive 7-atom penalty, and check width-32 primitive (still 1,046).
    """
    cut = 91
    atoms = (11, 17, 19, 23, 41, 43, 47)
    sa = verify_superadditivity(cut, atoms)
    require(sa["ok"], f"W32 superadditivity proof failed: {sa}", errors)
    up = sa["unit_pen"]

    out = {"superadditivity": {k: v for k, v in sa.items() if k != "unit_pen"}}
    for primitive, exp_council_k, exp_council_margin, exp_choices in (
        (False, 1034, Fraction(626260391, 71899644960), 10368),
        (True, 1046, Fraction(139, 32760), 8),
    ):
        cp = build_caps(32, primitive, tsv_data)
        var = {k: c for k, c in cp.items() if any(k % r == 0 for r in atoms)}
        fixed = {k: c for k, c in cp.items() if k not in var}
        best_max = None
        best_add = None
        count = 0
        for cc in product(*(range(c + 1) for c in var.values())):
            lc = dict(fixed)
            lc.update(zip(var, cc))
            pens = []
            reqs = {}
            for r in atoms:
                ct = sum(c for k, c in lc.items() if k % r == 0)
                req = max(0, r - ct) if ct else 0
                if req > 0:
                    reqs[r] = req
                pens.append(req * up[r])
            raw_off = sum(
                (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
                Fraction(0, 1),
            )
            off_max = raw_off - max(pens)
            off_add = raw_off - sum(pens, Fraction(0, 1))
            if best_max is None or off_max > best_max[0]:
                best_max = (off_max, lc, pens)
            if best_add is None or off_add > best_add[0]:
                best_add = (off_add, lc, reqs, sum(pens, Fraction(0, 1)))
            count += 1

        k_council, m_council_b, m_council_a = ub_from_offset(best_max[0], cut)
        k_add, m_add_b, m_add_a = ub_from_offset(best_add[0], cut)

        ok_council = (
            count == exp_choices
            and k_council == exp_council_k
            and m_council_b == exp_council_margin
        )
        require(
            ok_council,
            f"W32 Council prim={primitive} mismatch: count={count} K={k_council} m={frac_str(m_council_b)}",
            errors,
        )

        # Build witness at k_add - 1 for additive exact model
        low_list = [k for k, c in sorted(best_add[1].items()) for _ in range(c)]
        upg_list = [
            ceil_mult(cut, r) for r, req in sorted(best_add[2].items()) for _ in range(req)
        ]
        n_cut = (k_add - 1) - len(low_list) - len(upg_list)
        wit_ks = low_list + upg_list + [cut] * max(0, n_cut)
        defects = max_cofactor_defects(wit_ks) if n_cut >= 0 else {"fit_error": [0, n_cut, 0]}

        key = "prim" if primitive else "unfilt"
        out[key] = {
            "council_ok": ok_council,
            "choices": count,
            "council_k_min": k_council,
            "council_margin_at_k_minus_1": frac_str(m_council_b),
            "council_margin_at_k": frac_str(m_council_a),
            "w80_exact_k_min": k_add,
            "w80_exact_margin_at_k_minus_1": frac_str(m_add_b),
            "w80_exact_margin_at_k": frac_str(m_add_a),
            "w80_exact_reqs": {str(r): q for r, q in sorted(best_add[2].items())},
            "w80_witness_fits": (n_cut >= 0),
            "w80_witness_defects_at_k_minus_1": defects,
            "w80_witness_at_k_minus_1": {str(k): v for k, v in sorted(Counter(wit_ks).items())},
        }

    # Explicit W80 tightening verification
    w32_u_ok = (
        out["unfilt"]["w80_exact_k_min"] == 1035
        and out["unfilt"]["w80_exact_margin_at_k_minus_1"] == "241877/33153120"
        and out["unfilt"]["w80_witness_fits"]
        and out["unfilt"]["w80_witness_defects_at_k_minus_1"] == {}
    )
    require(w32_u_ok, f"W80 W32 unfiltered exact 1035 check failed: {out['unfilt']}", errors)

    # Also check W32 primitive with r=5 included
    atoms_p5 = (5, 11, 41, 47)
    sa_p5 = verify_superadditivity(cut, atoms_p5)
    require(sa_p5["ok"], f"W32 prim r=5 superadditivity failed: {sa_p5}", errors)
    cp_p = build_caps(32, True, tsv_data)
    var_p5 = {k: c for k, c in cp_p.items() if any(k % r == 0 for r in atoms_p5)}
    fix_p5 = {k: c for k, c in cp_p.items() if k not in var_p5}
    best_p5 = None
    for cc in product(*(range(c + 1) for c in var_p5.values())):
        lc = dict(fix_p5)
        lc.update(zip(var_p5, cc))
        pen = Fraction(0, 1)
        reqs = {}
        for r in atoms_p5:
            ct = sum(c for k, c in lc.items() if k % r == 0)
            req = max(0, r - ct) if ct else 0
            if req > 0:
                reqs[r] = req
                pen = pen + req * sa_p5["unit_pen"][r]
        off = sum(
            (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
            Fraction(0, 1),
        ) - pen
        if best_p5 is None or off > best_p5[0]:
            best_p5 = (off, lc, reqs)
    k_p5, m_p5_b, _ = ub_from_offset(best_p5[0], cut)
    w32_p5_ok = (k_p5 == 1046 and m_p5_b == Fraction(3793, 622440))
    require(w32_p5_ok, f"W32 prim r=5 check failed: K={k_p5} m={frac_str(m_p5_b)}", errors)
    out["prim_with_r5"] = {
        "ok": w32_p5_ok,
        "k_min": k_p5,
        "margin_at_k_minus_1": frac_str(m_p5_b),
        "reqs": {str(r): q for r, q in sorted(best_p5[2].items())},
    }
    out["w80_unfilt_1035_exact_ok"] = w32_u_ok
    return out


def verify_w64_w80(tsv_data, errors):
    """NEW Wave 80: exact superadditive bounds at width-64 (cut=123=3*41)."""
    cut = 123
    # 1. Unfiltered (13, 17, 19, 23, 29, 43, 47, 53)
    atoms_u = (13, 17, 19, 23, 29, 43, 47, 53)
    sa_u = verify_superadditivity(cut, atoms_u)
    require(sa_u["ok"], f"W64 unfilt superadditivity failed: {sa_u}", errors)
    cp_u = build_caps(64, False, tsv_data)
    raw_u_off = sum(
        (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in cp_u.items()),
        Fraction(0, 1),
    )
    k_u_triv, _, _ = ub_from_offset(raw_u_off, cut)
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
    best_u_per_prime = {}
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
        best_u_per_prime[str(r)] = {"counts": {str(k): v for k, v in best_r[1].items()}, "req": best_r[2]}
    k_u_w80, m_u_b, m_u_a = ub_from_offset(tot_u_off, cut)
    w64_u_ok = (k_u_triv == 1365 and k_u_w80 == 1372 and m_u_b == Fraction(44145161, 10936400475))
    require(w64_u_ok, f"W64 unfilt mismatch: triv={k_u_triv} w80={k_u_w80} m={frac_str(m_u_b)}", errors)

    # 2. Primitive (11, 13, 17, 19, 47)
    atoms_p = (11, 13, 17, 19, 47)
    sa_p = verify_superadditivity(cut, atoms_p)
    require(sa_p["ok"], f"W64 prim superadditivity failed: {sa_p}", errors)
    cp_p = build_caps(64, True, tsv_data)
    raw_p_off = sum(
        (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in cp_p.items()),
        Fraction(0, 1),
    )
    k_p_triv, _, _ = ub_from_offset(raw_p_off, cut)
    var_p = {k: c for k, c in cp_p.items() if any(k % r == 0 for r in atoms_p)}
    fix_p = {k: c for k, c in cp_p.items() if k not in var_p}
    best_p = None
    for cc in product(*(range(c + 1) for c in var_p.values())):
        lc = dict(fix_p)
        lc.update(zip(var_p, cc))
        pen = Fraction(0, 1)
        reqs = {}
        for r in atoms_p:
            ct = sum(c for k, c in lc.items() if k % r == 0)
            req = max(0, r - ct) if ct else 0
            if req > 0:
                reqs[r] = req
                pen = pen + req * sa_p["unit_pen"][r]
        off = sum(
            (c * (Fraction(1, k) - Fraction(1, cut)) for k, c in lc.items()),
            Fraction(0, 1),
        ) - pen
        if best_p is None or off > best_p[0]:
            best_p = (off, lc, reqs)
    k_p_w80, m_p_b, m_p_a = ub_from_offset(best_p[0], cut)
    w64_p_ok = (k_p_triv == 1408 and k_p_w80 == 1411 and m_p_b == Fraction(15907, 2518425))
    require(w64_p_ok, f"W64 prim mismatch: triv={k_p_triv} w80={k_p_w80} m={frac_str(m_p_b)}", errors)

    return {
        "ok": (w64_u_ok and w64_p_ok),
        "cut": cut,
        "unfilt": {
            "ok": w64_u_ok,
            "trivial_k_min": k_u_triv,
            "w80_k_min": k_u_w80,
            "margin_at_k_minus_1": frac_str(m_u_b),
            "margin_at_k": frac_str(m_u_a),
            "atoms": list(atoms_u),
            "superadditivity_ok": sa_u["ok"],
            "worst_pair": sa_u["worst_pair"],
            "worst_pair_margin": sa_u["worst_pair_margin"],
            "best_per_prime": best_u_per_prime,
        },
        "prim": {
            "ok": w64_p_ok,
            "trivial_k_min": k_p_triv,
            "w80_k_min": k_p_w80,
            "margin_at_k_minus_1": frac_str(m_p_b),
            "margin_at_k": frac_str(m_p_a),
            "atoms": list(atoms_p),
            "superadditivity_ok": sa_p["ok"],
            "worst_pair": sa_p["worst_pair"],
            "worst_pair_margin": sa_p["worst_pair_margin"],
            "reqs": {str(r): q for r, q in sorted(best_p[2].items())},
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


def main():
    t0 = time.monotonic_ns()
    errors = []
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80"))
    script_path = Path(__file__).resolve()

    ast_ok, ast_counts = check_ast_0_0_0(script_path, errors)
    w1024 = verify_w1024(repo_dir, errors)
    w8_16 = verify_w8_w16_council(w1024["data"], errors) if w1024.get("row_universe_ok") else {}
    w32 = verify_w32_council_and_w80(w1024["data"], errors) if w1024.get("row_universe_ok") else {}
    w64 = verify_w64_w80(w1024["data"], errors) if w1024.get("row_universe_ok") else {}

    m6_w32_1034_1046_ok = (
        w32.get("unfilt", {}).get("council_ok", False)
        and w32.get("prim", {}).get("council_ok", False)
    )
    cap_ok = (
        w1024.get("row_universe_ok", False)
        and w1024.get("w256_match_ok", False)
        and w1024.get("w512_match_ok", False)
        and w1024.get("w1024_match_ok", False)
        and w1024.get("boundary_spot_ok", False)
    )

    checks = {
        "ast_0_0_0": ast_ok,
        "m6_w8_771_772_verified": (
            w8_16.get("w8_unfilt", {}).get("ok", False)
            and w8_16.get("w8_prim", {}).get("ok", False)
        ),
        "m6_w16_860_863_verified": (
            w8_16.get("w16_unfilt", {}).get("ok", False)
            and w8_16.get("w16_prim", {}).get("ok", False)
        ),
        "m6_w32_1034_1046_verified": m6_w32_1034_1046_ok,
        "m6_w32_superadditivity_proved": w32.get("superadditivity", {}).get("ok", False),
        "m6_w32_w80_unfilt_1035_exact": w32.get("w80_unfilt_1035_exact_ok", False),
        "m6_w32_prim_r5_1046_verified": w32.get("prim_with_r5", {}).get("ok", False),
        "m6_w64_w80_1372_1411_verified": w64.get("ok", False),
        "capacity_1024_6144_verified": cap_ok,
        "capacity_1024_boundary_13_gcds_exact": (
            w1024.get("boundary_spot_ok", False)
            and w1024.get("boundary_spot_count", 0) == 13
        ),
    }

    all_pass = (len(errors) == 0) and all(checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    out = {
        "track": "T06",
        "status": "PASS" if all_pass else "FAIL",
        "skipped": [],
        "errors": errors,
        "m6_w32_unfiltered_bound": w32.get("unfilt", {}).get("council_k_min", 0),
        "m6_w32_primitive_bound": w32.get("prim", {}).get("council_k_min", 0),
        "m6_w32_unfiltered_w80_exact": w32.get("unfilt", {}).get("w80_exact_k_min", 0),
        "m6_w64_unfiltered_w80_bound": w64.get("unfilt", {}).get("w80_k_min", 0),
        "m6_w64_primitive_w80_bound": w64.get("prim", {}).get("w80_k_min", 0),
        "capacity_rows_verified": w1024.get("rows_verified", 0),
        "boundary_gcds_verified": w1024.get("boundary_spot_count", 0),
        "checks": checks,
        "ast_counts": ast_counts,
        "repo_dir": str(repo_dir),
        "elapsed_ms": elapsed_ms,
        "w8_w16_summary": w8_16,
        "w32_summary": w32,
        "w64_summary": w64,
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
