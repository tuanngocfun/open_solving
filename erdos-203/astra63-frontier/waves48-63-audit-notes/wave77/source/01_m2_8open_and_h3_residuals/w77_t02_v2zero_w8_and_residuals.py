#!/usr/bin/env python3
"""Wave 77 Track 2: H3 v2=0 Weight-8 Verification & 45 Large Residual Factors.

1. Independently verifies all 20 finite ordinary-polynomial branches across the 10
   proper K_0=0 ledger points in W73 (v_2=0, both v_3=0 and v_3!=0), confirming all
   20/20 are eliminated by weight <= 8 (closing the 5 W6_SURV in this finite scope).
2. Recomputes the 48 W65 outside-K_0 factors using the exact repaired active-column,
   content-preserving QQ[m]/(f_p) weight-6 augmented minor GCD, extracts all 45 large
   residual support integers (> 1 after stripping primes <= 19), and performs exact
   trial-division + Brent Pollard-rho + Miller-Rabin factorization, recording exact
   prime factorizations and cofactor bit-lengths for any remaining composites.

AST 0/0/0 guardrail: zero float literals, zero assert statements, zero ast.Div.
"""

import ast
import hashlib
import importlib.util
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import sys
import time
import sympy as sp

EXPECTED_GEN_SHA = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"
SMALL_STRIP_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)
W6_SURV_EXPECTED = 5
W6_ELIM_EXPECTED = 5
STATE_CAP = 100000


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"FAIL-CLOSED: {msg}")


def self_ast_audit(script_path):
    src = Path(script_path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(script_path))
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
    require(
        floats == 0 and asserts == 0 and divs == 0,
        f"AST audit failed: floats={floats}, asserts={asserts}, divs={divs}",
    )
    return floats, asserts, divs


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_ast_helpers(path):
    """Load only imports, docstring expr, and function definitions (skip trailing demos)."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    tree.body = [
        n
        for n in tree.body
        if isinstance(n, (ast.Expr, ast.ImportFrom, ast.FunctionDef))
    ]
    env = {}
    exec(compile(tree, str(path), "exec"), env)
    return env


def roots_count(coeffs, q):
    n = 0
    for x in range(q):
        v = 0
        for c in coeffs:
            v = (v * x + c) % q
        if v == 0:
            n += 1
    return n


def verify_20_ordinary_branches(base):
    """Independent exhaustive ordinary-polynomial verification of all 20 branches."""
    t_start = time.monotonic_ns()
    w67_path = base.joinpath(
        "wave67", "review", "derived-h3", "check_large_q_remainders.py"
    )
    ledger_path = base.joinpath(
        "wave73", "source", "01_h3_full_48_support_ledger", "h3_support_all48.jsonl"
    )
    require(w67_path.exists(), f"Missing W67 oracle: {w67_path}")
    require(ledger_path.exists(), f"Missing W73 ledger: {ledger_path}")

    w67 = load_ast_helpers(w67_path)
    calc = w67["calc"]
    solve = w67["solve"]
    get_m = w67["get_M"]
    extend = w67["extend"]

    cases = []
    for line in ledger_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        tup = tuple(row["tup"])
        for sq, roots in row["roots"].items():
            q = int(sq)
            if q <= max(tup):
                continue
            for m in roots:
                if not any(calc(tup, m, q, 0, [[1] for _ in tup])):
                    cases.append((row["row"], tup, q, m))

    unique_keys = {(tup, q, m) for _, tup, q, m in cases}
    require(
        len(cases) == 10 and len(unique_keys) == 10,
        f"Expected 10 distinct proper K0=0 points, got {len(cases)} ({len(unique_keys)} unique)",
    )

    w6_counts = {"W6_ELIM": 0, "W6_SURV": 0}
    w6_surv_keys = []
    branch_records = []
    branches_eliminated = 0

    for row_idx, tup, q, m in cases:
        m1, _ = get_m(tup, m, q, 1)
        sol1, basis1 = solve([[r[2], r[3]] for r in m1], [0] * len(m1), q)
        require(sol1 == [0, 0] and not basis1, f"Centering failure on {tup} q={q} m={m}")

        mats = {w: get_m(tup, m, q, w) for w in range(3, max(tup) + 1)}
        e0 = [[1, 0, 0] for _ in tup]
        m3, a3 = mats[3]
        p3, b3 = solve(m3, [0] * len(m3), q)
        require(p3 is not None and len(b3) == 1, f"Unexpected M3 kernel on {tup} q={q} m={m}")

        # Necessary W6 check with weights 4, 5 set to 0 (safe when w1=w2=0)
        v3_unit = [0, 0, 0, 0]
        for j, x in zip(a3, b3[0]):
            v3_unit[j] = x
        e_w6 = extend(e0, 3, v3_unit, tup)
        require(not any(calc(tup, m, q, 3, e_w6)), "M3 state mismatch")
        for w_zero in (4, 5):
            e_w6 = extend(e_w6, w_zero, [0, 0, 0, 0], tup)
        m6, a6 = mats[6]
        res6 = calc(tup, m, q, 6, e_w6)
        sol6, _ = solve(m6, [-r % q for r in res6], q)
        w6_status = "W6_ELIM" if sol6 is None else "W6_SURV"
        if sol6 is not None:
            vv6 = [0, 0, 0, 0]
            for j, x in zip(a6, sol6):
                vv6[j] = x
            require(
                not any(calc(tup, m, q, 6, extend(e_w6, 6, vv6, tup))),
                "W6 ordinary solution mismatch",
            )
        w6_counts[w6_status] += 1
        if w6_status == "W6_SURV":
            w6_surv_keys.append((row_idx, tup, q, m))

        # Full exhaustive enumeration of both v3=0 and v3!=0
        for branch_name, scalars in (("v3=0", (0,)), ("v3!=0", range(1, q))):
            states = []
            for s in scalars:
                v = [0, 0, 0, 0]
                for i, x in zip(a3, b3[0]):
                    v[i] = (s * x) % q
                st = extend(e0, 3, v, tup)
                require(not any(calc(tup, m, q, 3, st)), "M3 branch state mismatch")
                states.append(st)

            w3_count = len(states)
            max_states = w3_count
            elim_weight = None
            per_weight = {"3": w3_count}

            for w in range(4, max(tup) + 1):
                mw, aw = mats[w]
                nxt = []
                for e_state in states:
                    residual = calc(tup, m, q, w, e_state)
                    if not mw:
                        pw = [0] * len(aw)
                        bbw = [[int(i == j) for i in range(len(aw))] for j in range(len(aw))]
                    else:
                        pw, bbw = solve(mw, [-r % q for r in residual], q)
                    if pw is None:
                        continue
                    require(
                        q ** len(bbw) <= q * q,
                        f"Too many free choices on {tup} q={q} m={m} w={w}",
                    )
                    for scales in product(range(q), repeat=len(bbw)):
                        vv = [0, 0, 0, 0]
                        for j, i in enumerate(aw):
                            vv[i] = (pw[j] + sum(sc * vec[j] for sc, vec in zip(scales, bbw))) % q
                        enew = extend(e_state, w, vv, tup)
                        require(not any(calc(tup, m, q, w, enew)), "Weight remainder mismatch")
                        if any(
                            len(e_poly) == deg + 1 and roots_count(e_poly, q) != deg
                            for e_poly, deg in zip(enew, tup)
                        ):
                            continue
                        nxt.append(enew)
                    require(len(nxt) <= STATE_CAP, f"State cap {STATE_CAP} exceeded")
                states = nxt
                per_weight[str(w)] = len(states)
                if len(states) > max_states:
                    max_states = len(states)
                if not states:
                    elim_weight = w
                    break

            require(not states and elim_weight is not None and elim_weight <= 8,
                    f"Branch survived or exceeded w8: {tup} q={q} m={m} {branch_name}")
            branches_eliminated += 1
            branch_records.append({
                "row": row_idx,
                "shape": list(tup),
                "q": q,
                "m": m,
                "w6_status": w6_status,
                "branch": branch_name,
                "w3_states": w3_count,
                "max_states": max_states,
                "elim_weight": elim_weight,
                "per_weight": per_weight,
            })

    require(
        w6_counts["W6_ELIM"] == W6_ELIM_EXPECTED and w6_counts["W6_SURV"] == W6_SURV_EXPECTED,
        f"Unexpected W6 counts: {w6_counts}",
    )
    require(branches_eliminated == 20, f"Expected 20 eliminated branches, got {branches_eliminated}")
    elapsed_ms = (time.monotonic_ns() - t_start) // 1000000
    return {
        "proper_k0_zero_points": len(cases),
        "w6_counts": w6_counts,
        "w6_surv_closed_count": len(w6_surv_keys),
        "branches_total": 20,
        "branches_eliminated": branches_eliminated,
        "max_elim_weight": max(r["elim_weight"] for r in branch_records),
        "elapsed_ms": elapsed_ms,
        "branches": branch_records,
    }


def det_qq_mod_fp(mat, fp_q, m_sym):
    """Exact determinant over QQ[m]/(fp_q) without stripping any integer content."""
    n = len(mat)
    if n == 1:
        return mat[0][0].rem(fp_q)
    if n == 2:
        return (mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]).rem(fp_q)
    tot = sp.Poly(0, m_sym, domain=sp.QQ)
    for j in range(n):
        el = mat[0][j]
        if el.is_zero:
            continue
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = (el * det_qq_mod_fp(sub, fp_q, m_sym)).rem(fp_q)
        tot = tot + term if j % 2 == 0 else tot - term
    return tot.rem(fp_q)


def poly_qq_to_zz_preserve_content(pq, m_sym):
    """Clear rational denominators by exact lcm ONLY. Never divide by integer content."""
    if pq.is_zero:
        return sp.Poly(0, m_sym, domain=sp.ZZ), 0
    den = 1
    coeffs_q = pq.all_coeffs()
    for c in coeffs_q:
        den = math.lcm(den, int(c.denominator))
    cs_z = [int(c.numerator) * (den // int(c.denominator)) for c in coeffs_q]
    return sp.Poly.from_list(cs_z, m_sym, domain=sp.ZZ), den


def brent_pollard_rho(n, max_iters=200000):
    """Exact integer Brent variant of Pollard's rho; returns nontrivial factor or None."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for c in range(1, 20):
        y = 2
        r = 1
        q = 1
        m = 128
        g = 1
        ys = y
        x = y
        iters = 0
        while g == 1 and iters < max_iters:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1 and iters < max_iters:
                ys = y
                lim = min(m, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                    iters += 1
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1 and iters < max_iters:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
                iters += 1
        if 1 < g < n:
            return g
    return None


def factor_residual_exact(n, trial_bound=100000, rho_iters=200000, sympy_limit=200000):
    """Attempt exact factorization of positive integer n (already stripped of primes <= 19)."""
    factors = {}
    unfactored = []

    def add_factor(p):
        factors[p] = factors.get(p, 0) + 1

    # 1. Trial division by small primes up to trial_bound
    rem = n
    for p in sp.primerange(23, trial_bound + 1):
        if p * p > rem:
            break
        if rem % p == 0:
            while rem % p == 0:
                add_factor(int(p))
                rem //= int(p)

    # 2. Recursive split stack: isprime -> Brent Pollard-rho -> bounded sympy.factorint
    stack = [rem] if rem > 1 else []
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if sp.isprime(cur):
            add_factor(int(cur))
            continue
        d = brent_pollard_rho(cur, max_iters=rho_iters)
        if d is not None and 1 < d < cur:
            stack.append(d)
            stack.append(cur // d)
            continue
        # Bounded sympy.factorint fallback (handles ECM/QS/rho with different params)
        sub_facs = sp.factorint(cur, limit=sympy_limit)
        progressed = False
        for fac, exp in sub_facs.items():
            fac_i = int(fac)
            if fac_i < cur:
                progressed = True
            if sp.isprime(fac_i):
                factors[fac_i] = factors.get(fac_i, 0) + int(exp)
            else:
                for _ in range(int(exp)):
                    if progressed:
                        stack.append(fac_i)
                    else:
                        unfactored.append(fac_i)

    # Verify exact reconstruction
    prod_fac = 1
    for p, e in factors.items():
        require(sp.isprime(p), f"Non-prime factor recorded: {p}")
        prod_fac *= p ** e
    cofactor = 1
    for u in unfactored:
        cofactor *= u
    require(prod_fac * cofactor == n, f"Factorization reconstruction mismatch for {n}")

    return {
        "complete": len(unfactored) == 0,
        "factors": {str(p): factors[p] for p in sorted(factors)},
        "unfactored_cofactors": [
            {"value": str(u), "bits": u.bit_length(), "is_prime": False}
            for u in sorted(unfactored)
        ],
        "cofactor_bits": cofactor.bit_length() if cofactor > 1 else 0,
        "max_prime_bits": max((p.bit_length() for p in factors), default=0),
    }


def compute_and_factor_45_residuals(mod):
    t_start = time.monotonic_ns()
    m_sym = mod.M_SYM
    cases_48 = mod.enumerate_h3_outside_k0()
    require(len(cases_48) == 48, f"Expected 48 W65 factors, got {len(cases_48)}")

    zero_minor_rows = []
    no_generic_rank3_rows = []
    rows_g1 = 0
    rows_g_gt1 = 0
    lc_exceptional_primes = set()
    content_primes_seen = set()
    large_residuals = []

    for idx, (shape, f, _exp) in enumerate(cases_48, 1):
        a, b, c, d = shape
        fq = sp.Poly(f, m_sym, domain=sp.QQ)
        lc_f = abs(int(f.LC()))
        if lc_f > 1:
            for p_lc in sp.primefactors(lc_f):
                lc_exceptional_primes.add(int(p_lc))

        def to_fq(k_d):
            return sp.Poly(mod.dict_to_poly_z(k_d), m_sym, domain=sp.QQ).rem(fq)

        m3_raw = mod.build_mk_dict(a, b, c, d, 3)
        m3 = [[to_fq(k) for k in row] for row in m3_raw]
        m6_raw = mod.build_mk_dict(a, b, c, d, 6)

        v = None
        for rows in combinations(range(4), 3):
            cand = []
            for j in range(4):
                sub = [[m3[r][s] for s in range(4) if s != j] for r in rows]
                c0 = det_qq_mod_fp(sub, fq, m_sym)
                cand.append(c0 if j % 2 == 0 else -c0)
            if any(not x.is_zero for x in cand):
                v = cand
                break
        if v is None:
            no_generic_rank3_rows.append((idx, list(shape)))
            continue

        for r in range(4):
            acc = sp.Poly(0, m_sym, domain=sp.QQ)
            for j in range(4):
                acc = (acc + m3[r][j] * v[j]).rem(fq)
            require(acc.is_zero, f"Row {idx} {shape}: M3 * v != 0 mod fp")

        r6 = []
        for t in range(7):
            ub = a - 1 - 6 + t
            vb = b - 1 - t
            val = sp.Poly(0, m_sym, domain=sp.QQ)
            for x, y in combinations(range(4), 2):
                ds = [0, 0, 0, 0]
                ds[x] = 3
                ds[y] = 3
                val = (
                    val
                    + v[x]
                    * v[y]
                    * to_fq(mod.k_dict(ub + ds[0], vb + ds[1], c - ds[2], d - ds[3]))
                ).rem(fq)
            if a < 6:
                val = (val + v[0] * v[0] * to_fq(m6_raw[t][0])).rem(fq)
            if b < 6:
                val = (val + v[1] * v[1] * to_fq(m6_raw[t][1])).rem(fq)
            r6.append(-val)

        active = [j for j, n in enumerate(shape) if n >= 6]
        aug = [[to_fq(m6_raw[t][j]) for j in active] + [r6[t]] for t in range(7)]
        minor_order = len(active) + 1
        g = 0
        for rows in combinations(range(7), minor_order):
            p = det_qq_mod_fp([aug[t] for t in rows], fq, m_sym)
            if p.is_zero:
                continue
            num_z, _ = poly_qq_to_zz_preserve_content(p, m_sym)
            num_cont = 0
            for c_val in num_z.all_coeffs():
                num_cont = math.gcd(num_cont, abs(int(c_val)))
            if 1 < num_cont < 1000000:
                for cp in sp.primefactors(num_cont):
                    content_primes_seen.add(int(cp))
            raw = abs(int(sp.resultant(num_z, f, m_sym)))
            g = math.gcd(g, raw)
            if g == 1:
                break

        if g == 0:
            zero_minor_rows.append((idx, list(shape), active))
        elif g == 1:
            rows_g1 += 1
        else:
            rows_g_gt1 += 1
            g_res = g
            for q_sm in SMALL_STRIP_PRIMES:
                while g_res and g_res % q_sm == 0:
                    g_res //= q_sm
            if g_res > 1:
                large_residuals.append((idx, list(shape), active, g_res, lc_f))

    require(len(no_generic_rank3_rows) == 0, f"NO_GENERIC_RANK3 rows: {no_generic_rank3_rows}")
    require(len(zero_minor_rows) == 0, f"ZERO minor rows: {zero_minor_rows}")
    require(len(large_residuals) == 45, f"Expected 45 large residuals, got {len(large_residuals)}")

    t_fac_start = time.monotonic_ns()
    factored_complete = 0
    factored_partial = 0
    residual_results = []
    max_residual_bits = 0
    max_unfactored_bits = 0
    distinct_primes = set()

    for idx, shape, active, g_res, lc_f in large_residuals:
        bits = g_res.bit_length()
        if bits > max_residual_bits:
            max_residual_bits = bits
        fres = factor_residual_exact(g_res)
        if fres["complete"]:
            factored_complete += 1
        else:
            factored_partial += 1
            if fres["cofactor_bits"] > max_unfactored_bits:
                max_unfactored_bits = fres["cofactor_bits"]
        for p_str in fres["factors"]:
            distinct_primes.add(int(p_str))
        residual_results.append({
            "row": idx,
            "shape": shape,
            "active": active,
            "lc": lc_f,
            "residual_bits": bits,
            "residual_value": str(g_res),
            "complete": fres["complete"],
            "factors": fres["factors"],
            "unfactored_cofactors": fres["unfactored_cofactors"],
            "cofactor_bits": fres["cofactor_bits"],
            "max_prime_bits": fres["max_prime_bits"],
        })

    t_gcd_ms = (t_fac_start - t_start) // 1000000
    t_fac_ms = (time.monotonic_ns() - t_fac_start) // 1000000
    return {
        "rows_total": 48,
        "no_generic_rank3_rows": len(no_generic_rank3_rows),
        "zero_minor_rows": len(zero_minor_rows),
        "rows_g1": rows_g1,
        "rows_g_gt1": rows_g_gt1,
        "residuals_gt1_after_strip_19": len(large_residuals),
        "factored_complete": factored_complete,
        "factored_partial": factored_partial,
        "max_residual_bits": max_residual_bits,
        "max_unfactored_cofactor_bits": max_unfactored_bits,
        "distinct_residual_primes_count": len(distinct_primes),
        "max_residual_prime": str(max(distinct_primes)) if distinct_primes else "0",
        "max_residual_prime_bits": max(distinct_primes).bit_length() if distinct_primes else 0,
        "lc_exceptional_primes": sorted(lc_exceptional_primes),
        "content_primes_seen": sorted(content_primes_seen),
        "gcd_elapsed_ms": t_gcd_ms,
        "factor_elapsed_ms": t_fac_ms,
        "residuals": residual_results,
    }


def main():
    t0 = time.monotonic_ns()
    floats, asserts, divs = self_ast_audit(__file__)

    repo_root = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w77"))
    base = repo_root.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    gen_path = base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    require(gen_path.exists(), f"Missing generator: {gen_path}")
    gen_sha = hashlib.sha256(gen_path.read_bytes()).hexdigest()
    require(gen_sha == EXPECTED_GEN_SHA, f"Generator SHA mismatch: {gen_sha}")

    # Part 1: 20 finite ordinary-polynomial branches
    part1 = verify_20_ordinary_branches(base)

    # Part 2: 45 large residual support integers from T01
    mod = load_module("w65_gen", gen_path)
    part2 = compute_and_factor_45_residuals(mod)

    total_ms = (time.monotonic_ns() - t0) // 1000000
    summary = {
        "track": "T02",
        "status": "PASS",
        "ast": {"floats": floats, "asserts": asserts, "divs": divs},
        "gen_sha256": gen_sha,
        "total_elapsed_ms": total_ms,
        "v2zero_w8": {
            "proper_k0_zero_points": part1["proper_k0_zero_points"],
            "w6_counts": part1["w6_counts"],
            "w6_surv_closed_count": part1["w6_surv_closed_count"],
            "branches_total": part1["branches_total"],
            "branches_eliminated": part1["branches_eliminated"],
            "max_elim_weight": part1["max_elim_weight"],
            "elapsed_ms": part1["elapsed_ms"],
        },
        "residuals_45": {
            "rows_total": part2["rows_total"],
            "no_generic_rank3_rows": part2["no_generic_rank3_rows"],
            "zero_minor_rows": part2["zero_minor_rows"],
            "rows_g1": part2["rows_g1"],
            "rows_g_gt1": part2["rows_g_gt1"],
            "residuals_gt1_after_strip_19": part2["residuals_gt1_after_strip_19"],
            "factored_complete": part2["factored_complete"],
            "factored_partial": part2["factored_partial"],
            "max_residual_bits": part2["max_residual_bits"],
            "max_unfactored_cofactor_bits": part2["max_unfactored_cofactor_bits"],
            "distinct_residual_primes_count": part2["distinct_residual_primes_count"],
            "max_residual_prime_bits": part2["max_residual_prime_bits"],
            "lc_exceptional_primes": part2["lc_exceptional_primes"],
            "content_primes_seen": part2["content_primes_seen"],
            "gcd_elapsed_ms": part2["gcd_elapsed_ms"],
            "factor_elapsed_ms": part2["factor_elapsed_ms"],
        },
    }

    out_path = Path("/tmp/w77_t02_v2zero_w8_and_residuals.json")
    full_payload = {"summary": summary, "v2zero_branches": part1["branches"], "residual_details": part2["residuals"]}
    out_path.write_text(json.dumps(full_payload, indent=2), encoding="utf-8")

    # Emit single structured JSON summary line
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
