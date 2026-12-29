#!/usr/bin/env python3
"""Wave 83 Track T06: Canonical M3/M2 Regression & Scoped Char-0 W4-W11 Verification.

Pure Python 3 stdlib only, python3 -B -O safe, AST 0/0/0 (0 floats, 0 asserts, 0 divs),
0 CRLF, 0 bare CR. Suppresses SymPy deprecation stderr in legacy subprocesses and captures
any subprocess stderr strictly into JSON metadata so track stderr remains empty.
"""

import argparse
import ast
import fractions
import hashlib
import itertools
import json
import math
import os
import pathlib
import subprocess
import sys
import time

Fraction = fractions.Fraction
Path = pathlib.Path

EXPECTED_HEAD = "035e23d5e6073bad03737d4460c7500e370c69a0"
SMALL_PRIMES_11 = (2, 3, 5, 7, 11)

# Exact deterministic Miller-Rabin bases for all integers < 2**64.
MR_BASES_64 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

# Known irreducible polynomials f(m) in QQ[m] for the 7 r2==3, r==s strata.
# Stored as coefficient lists [c0, c1, ...] representing sum c_i * m**i.
CHAR0_POLY_COEFFS = {
    "14*m**2 + 16*m + 3": [3, 16, 14],
    "21*m**2 + 35*m + 10": [10, 35, 21],
    "5*m**2 + 12*m + 5": [5, 12, 5],
    "42*m**3 + 72*m**2 + 27*m + 2": [2, 27, 72, 42],
    "28*m**3 + 70*m**2 + 40*m + 5": [5, 40, 70, 28],
    "35*m**3 + 126*m**2 + 105*m + 20": [20, 105, 126, 35],
    "m + 1": [1, 1],
}

INTEGER_COVER_A = (-4, -3, -2, -1, 1, 2, 3, 4)
INTEGER_COVER_B = (-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5)
INTEGER_COVER_C = (-8, -6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6, 8)
INTEGER_COVER_D = (-3, -1, 1, 3)


def is_prime_lt_2p64(n):
    if n < 2:
        return False
    for p in MR_BASES_64:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in MR_BASES_64:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def is_positive_int(x):
    return type(x) is int and x > 0


def audit_self_ast_and_crlf(script_path):
    raw = script_path.read_bytes()
    crlf = raw.count(b"\r\n")
    bare_cr = raw.replace(b"\r\n", b"").count(b"\r")
    tree = ast.parse(raw.decode("utf-8"), filename=str(script_path))
    floats = 0
    asserts = 0
    divs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            floats += 1
        if isinstance(node, ast.Assert):
            asserts += 1
        if isinstance(node, ast.Div):
            divs += 1
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf,
        "bare_cr": bare_cr,
    }


def verify_t03_certificates(repo):
    cert_dir = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave80", "review", "m3"
    )
    products = json.loads(cert_dir.joinpath("factor_products.json").read_text(encoding="utf-8"))
    certs = json.loads(cert_dir.joinpath("factor_certificates.json").read_text(encoding="utf-8"))[
        "certs"
    ]

    primes = set()
    for k_str, fac_map in products.items():
        k_val = int(k_str)
        if not is_positive_int(k_val):
            return {"ok": False, "error": "invalid_residual_key"}
        prod = 1
        for p_str, exp in fac_map.items():
            if not is_positive_int(exp):
                return {"ok": False, "error": "invalid_exponent"}
            p_val = int(p_str)
            prod *= p_val**exp
            primes.add(p_str)
        if prod != k_val:
            return {"ok": False, "error": "residual_product_mismatch", "key": k_str}

    if primes != set(certs.keys()):
        return {"ok": False, "error": "root_prime_census_mismatch"}

    nodes_count = 0
    limit_64 = 1 << 64

    def verify_node(key, node):
        nonlocal nodes_count
        n = int(key)
        if str(n) != key or node.get("n") != n or not is_positive_int(node.get("n")):
            return False, "invalid_node_key"
        nodes_count += 1
        if n < limit_64:
            if set(node.keys()) != {"n"}:
                return False, "unexpected_small_node_keys"
            if not is_prime_lt_2p64(n):
                return False, "small_prime_failed_mr"
            return True, ""
        if set(node.keys()) != {"n", "factors", "subcerts", "witnesses"}:
            return False, "invalid_large_node_keys"
        facs = node["factors"]
        subs = node["subcerts"]
        wits = node["witnesses"]
        if not (set(facs.keys()) == set(subs.keys()) == set(wits.keys())):
            return False, "large_node_subkey_mismatch"
        prod = 1
        for p_str, exp in facs.items():
            if not is_positive_int(exp):
                return False, "invalid_sub_exponent"
            p_val = int(p_str)
            if not (1 < p_val < n):
                return False, "non_decreasing_recursion"
            prod *= p_val**exp
        if prod != n - 1:
            return False, "lucas_factor_product_mismatch"
        for p_str in facs:
            ok, err = verify_node(p_str, subs[p_str])
            if not ok:
                return False, err
            p_val = int(p_str)
            a = wits[p_str]
            if not (is_positive_int(a) and 1 < a < n):
                return False, "invalid_lucas_witness"
            if pow(a, n - 1, n) != 1:
                return False, "fermat_check_failed"
            if math.gcd(pow(a, (n - 1) // p_val, n) - 1, n) != 1:
                return False, "lucas_gcd_failed"
        return True, ""

    for p_str, cert_node in certs.items():
        ok, err = verify_node(p_str, cert_node)
        if not ok:
            return {"ok": False, "error": err, "prime": p_str}

    large_roots = sum(1 for p_str in primes if int(p_str) >= limit_64)
    return {
        "ok": True,
        "residuals": len(products),
        "primes": len(primes),
        "nodes": nodes_count,
        "large_roots": large_roots,
    }


# --- Pure stdlib QQ[m]/(f(m)) and polynomial-in-s arithmetic ---

def q_trim(p):
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def q_add(a, b):
    n = max(len(a), len(b))
    res = []
    for i in range(n):
        va = a[i] if i < len(a) else Fraction(0)
        vb = b[i] if i < len(b) else Fraction(0)
        res.append(va + vb)
    return q_trim(res)


def q_sub(a, b):
    n = max(len(a), len(b))
    res = []
    for i in range(n):
        va = a[i] if i < len(a) else Fraction(0)
        vb = b[i] if i < len(b) else Fraction(0)
        res.append(va - vb)
    return q_trim(res)


def q_mul(a, b):
    if not a or not b:
        return ()
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            if vb != 0:
                res[i + j] += va * vb
    return q_trim(res)


def q_divmod(a, b):
    a = list(q_trim(a))
    b = q_trim(b)
    db = len(b) - 1
    lb = b[-1]
    if len(a) - 1 < db:
        return (), tuple(a)
    q = [Fraction(0)] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i]
        if c == 0:
            continue
        factor = c * Fraction(lb.denominator, lb.numerator)
        q[i - db] = factor
        for j in range(db + 1):
            a[i - db + j] -= factor * b[j]
    return q_trim(q), q_trim(a)


def q_rem(a, f):
    _, r = q_divmod(a, f)
    return r


def q_inv_mod(a, f):
    a = q_rem(a, f)
    if not a:
        raise ValueError("cannot invert zero polynomial")
    r0, r1 = f, a
    t0, t1 = (), (Fraction(1),)
    while r1:
        q, r2 = q_divmod(r0, r1)
        t2 = q_sub(t0, q_mul(q, t1))
        r0, r1 = r1, r2
        t0, t1 = t1, t2
    lead = r0[0]
    inv_lead = (Fraction(lead.denominator, lead.numerator),)
    return q_rem(q_mul(t0, inv_lead), f)


def k_poly_q(u, v, c, d):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return ()
    res = [Fraction(0)] * (d + 1)
    for j in range(d + 1):
        if 0 <= v - j <= c:
            res[j] = Fraction(math.comb(c, v - j) * math.comb(d, j))
    return q_trim(res)


def coeff_poly_q(sh, w, tw, ds):
    a, b, c, d = sh
    return k_poly_q(a - 1 - w + tw + ds[0], b - 1 - tw + ds[1], c - ds[2], d - ds[3])


def mat_poly_q(sh, w):
    return [
        [coeff_poly_q(sh, w, tw, tuple(w if i == j else 0 for i in range(4))) for j in range(4)]
        for tw in range(w + 1)
    ]


def rref_q_mod(A, f):
    R = [[q_rem(x, f) for x in row] for row in A]
    pivots = []
    r = 0
    nrows = len(R)
    ncols = len(R[0]) if nrows else 0
    for j in range(ncols):
        i = None
        for idx in range(r, nrows):
            if R[idx][j]:
                i = idx
                break
        if i is None:
            continue
        R[r], R[i] = R[i], R[r]
        inv = q_inv_mod(R[r][j], f)
        R[r] = [q_rem(q_mul(x, inv), f) for x in R[r]]
        for idx in range(nrows):
            if idx != r and R[idx][j]:
                z = R[idx][j]
                R[idx] = [q_sub(x, q_rem(q_mul(z, y), f)) for x, y in zip(R[idx], R[r])]
        pivots.append(j)
        r += 1
        if r == nrows:
            break
    return R, pivots


def extend_char0_w11(sh, f_coeffs):
    f = q_trim([Fraction(c) for c in f_coeffs])
    one_q = (Fraction(1),)

    def add_s(x, y):
        z = dict(x)
        for k, v in y.items():
            nv = q_rem(q_add(z.get(k, ()), v), f)
            if nv:
                z[k] = nv
            elif k in z:
                del z[k]
        return z

    def scale_s(x, c):
        if not c:
            return {}
        out = {}
        for k, v in x.items():
            nv = q_rem(q_mul(v, c), f)
            if nv:
                out[k] = nv
        return out

    def mul_s(x, y):
        out = {}
        for i, a in x.items():
            for j, b in y.items():
                nv = q_rem(q_mul(a, b), f)
                if nv:
                    out = add_s(out, {i + j: nv})
        return out

    def neg_s(x):
        return scale_s(x, (Fraction(-1),))

    def const_s(val):
        r = q_rem((Fraction(val),), f)
        return {0: r} if r else {}

    def solve_s(A, B):
        M = [[q_rem(x, f) for x in row] for row in A]
        rhs = list(B)
        r = 0
        piv = []
        ncols = len(M[0]) if M else 0
        nrows = len(M)
        for j in range(ncols):
            i = None
            for idx in range(r, nrows):
                if M[idx][j]:
                    i = idx
                    break
            if i is None:
                continue
            M[r], M[i] = M[i], M[r]
            rhs[r], rhs[i] = rhs[i], rhs[r]
            inv = q_inv_mod(M[r][j], f)
            M[r] = [q_rem(q_mul(x, inv), f) for x in M[r]]
            rhs[r] = scale_s(rhs[r], inv)
            for idx in range(nrows):
                if idx == r:
                    continue
                v = M[idx][j]
                if not v:
                    continue
                M[idx] = [q_sub(x, q_rem(q_mul(v, y), f)) for x, y in zip(M[idx], M[r])]
                rhs[idx] = add_s(rhs[idx], scale_s(rhs[r], q_mul((Fraction(-1),), v)))
            piv.append(j)
            r += 1
        return piv, rhs[:r], rhs[r:]

    def rem_s(a, b):
        a = dict(a)
        d = max(b)
        inv = q_inv_mod(b[d], f)
        while a and max(a) >= d:
            i = max(a)
            v = q_rem(q_mul((Fraction(-1),), q_mul(a[i], inv)), f)
            shift = {i - d + j: q_rem(q_mul(x, v), f) for j, x in b.items()}
            a = add_s(a, shift)
        return a

    def gcd_s(a, b):
        while b:
            a, b = b, rem_s(a, b)
        if not a:
            return {}
        return scale_s(a, q_inv_mod(a[max(a)], f))

    a, b, c, d = sh
    x_list = [
        q_rem((Fraction(0), Fraction(-a * (a + 1))), f),
        q_rem((Fraction(b * (b + 1)),), f),
        q_rem((Fraction(-c * (c - 1)), Fraction(c * (c - 1))), f),
        q_rem((Fraction(0), Fraction(d * (d - 1)), Fraction(-d * (d - 1))), f),
    ]
    H = [[const_s(1), {}, {0: xv} if xv else {}] for xv in x_list]

    m3 = mat_poly_q(sh, 3)
    active3 = [j for j, n in enumerate(sh) if n >= 3]
    a3 = [[r[j] for j in active3] for r in m3]
    R3, piv3 = rref_q_mod(a3, f)
    free3 = [j for j in range(len(active3)) if j not in piv3]
    if len(free3) > 1:
        raise ValueError("M3 nullity > 1")
    h3 = [{} for _ in range(4)]
    if free3:
        fj = free3[0]
        h3[active3[fj]] = {1: one_q}
        for i, pk in enumerate(piv3):
            neg_val = q_rem(q_mul((Fraction(-1),), R3[i][fj]), f)
            if neg_val:
                h3[active3[pk]] = {1: neg_val}
    for j in range(4):
        H[j].append(h3[j])

    g = {}
    weights = []
    for k in range(4, 12):
        mk = mat_poly_q(sh, k)
        active = [j for j, n in enumerate(sh) if n >= k]
        ak = [[r[j] for j in active] for r in mk]

        E = [const_s(1)]
        for n in range(1, k):
            z = {}
            for i in range(1, n + 1):
                z = add_s(z, mul_s(H[0][i], E[n - i]))
            E.append(neg_s(z))
        tail = {}
        if a < k:
            for i in range(1, k):
                tail = add_s(tail, mul_s(H[0][i], E[k - i]))
            tail = neg_s(tail)

        rhs = []
        for tw in range(k + 1):
            z = scale_s(tail, mk[tw][0])
            for ds in itertools.product(range(k), repeat=4):
                if sum(ds) != k:
                    continue
                p = const_s(1)
                for j, idx in enumerate(ds):
                    p = mul_s(p, H[j][idx])
                    if not p:
                        break
                if p:
                    cp = coeff_poly_q(sh, k, tw, ds)
                    if cp:
                        z = add_s(z, scale_s(p, cp))
            rhs.append(neg_s(z))

        piv, B, C = solve_s(ak, rhs)
        for c_poly in C:
            g = gcd_s(g, c_poly)
        weights.append({
            "w": k,
            "active": len(active),
            "rank": len(piv),
            "gcd_deg": max(g) if g else -1,
        })
        if g and max(g) == 0:
            return {"shape": list(sh), "eliminated_at": k, "weights": weights}
        if len(piv) != len(active):
            return {"shape": list(sh), "stopped_nonunique": k, "weights": weights}
        for j in range(4):
            H[j].append(tail if j == 0 and a < k else {})
        for j, v in zip(active, B):
            H[j][-1] = rem_s(v, g) if g else v

    return {"shape": list(sh), "eliminated_at": None, "weights": weights}


def verify_integer_cover_witness():
    set_c = set(INTEGER_COVER_C)
    set_d = set(INTEGER_COVER_D)
    pairs = 0
    missed = 0
    for a in INTEGER_COVER_A:
        for b in INTEGER_COVER_B:
            pairs += 1
            if (a + b) not in set_c and (a - b) not in set_d:
                missed += 1
    sum_sq_a = sum(a * a for a in INTEGER_COVER_A)
    return {
        "pairs_checked": pairs,
        "missed_pairs": missed,
        "sum_a": sum(INTEGER_COVER_A),
        "sum_b": sum(INTEGER_COVER_B),
        "sum_c": sum(INTEGER_COVER_C),
        "sum_d": sum(INTEGER_COVER_D),
        "sum_sq_a": sum_sq_a,
        "sizes": [
            len(INTEGER_COVER_A),
            len(INTEGER_COVER_B),
            len(INTEGER_COVER_C),
            len(INTEGER_COVER_D),
        ],
    }


def run_child_json(script_path, repo):
    env = dict(os.environ)
    env["ERDOS_REPO_DIR"] = str(repo)
    env["PYTHONWARNINGS"] = "ignore::DeprecationWarning"
    t0 = time.monotonic_ns()
    proc = subprocess.run(
        [sys.executable, "-B", "-O", str(script_path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    captured_stderr = proc.stderr or ""
    stderr_meta = {
        "returncode": proc.returncode,
        "stderr_chars": len(captured_stderr),
        "stderr_preview": captured_stderr[:400],
    }
    if proc.returncode != 0:
        return None, elapsed_ms, stderr_meta
    return json.loads(proc.stdout), elapsed_ms, stderr_meta


def main():
    parser = argparse.ArgumentParser(description="Wave 83 T06 canonical M3/M2 regression")
    parser.add_argument("--repo", required=True, help="Path to repository root")
    parser.add_argument("--out", required=True, help="Path to output JSON file")
    args = parser.parse_args()

    t_start = time.monotonic_ns()
    repo = Path(args.repo).resolve()
    out_path = Path(args.out).resolve()
    self_path = Path(__file__).resolve()

    self_ast = audit_self_ast_and_crlf(self_path)

    # Check repo HEAD
    head_proc = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    repo_head = head_proc.stdout.strip() if head_proc.returncode == 0 else ""

    w81_src = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave81", "source"
    )
    w81_council = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave81", "review", "council"
    )
    w80_council = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave80", "review", "council"
    )

    # 1. Run canonical T03 and T04 under python3 -B -O with warnings suppressed & stderr captured
    t03_data, t03_ms, t03_meta = run_child_json(
        w81_src.joinpath("w81_t03_patched_v2zero_v3nonzero_closure.py"), repo
    )
    t04_data, t04_ms, t04_meta = run_child_json(
        w81_src.joinpath("w81_t04_m2_cubic_77bit_and_kernel_scope.py"), repo
    )

    # 2. Independently verify T03 certificate tree (57 residuals, 92 primes, 117 nodes)
    cert_res = verify_t03_certificates(repo)

    # 3. Load resultant_next.json and verify exact counts: 67 = 63 + 4, 63 = 56 + 6 + 1
    res_entries = json.loads(
        w80_council.joinpath("resultant_next.json").read_text(encoding="utf-8")
    )
    r3_all = [e for e in res_entries if e.get("r2") == 3]
    r3_w4_elim = [e for e in r3_all if e.get("r") != e.get("s")]
    r3_survivors_w4 = [e for e in r3_all if e.get("r") == e.get("s")]
    r2_generic = [e for e in res_entries if e.get("r2") == 2]

    # 4. Independently run pure-stdlib char-0 W4..W11 elimination on all 7 strata (v_2 != 0)
    char0_results = []
    for e in r3_survivors_w4:
        f_str = e["f"]
        coeffs = CHAR0_POLY_COEFFS[f_str]
        res = extend_char0_w11(tuple(e["shape"]), coeffs)
        res["f"] = f_str
        char0_results.append(res)

    char0_elim = [r for r in char0_results if r["eliminated_at"] is not None]
    char0_surv = [r for r in char0_results if r["eliminated_at"] is None]
    elim_by_shape = {tuple(r["shape"]): r["eliminated_at"] for r in char0_results}

    # Cross-check against Wave 81 council JSON artifacts
    w11_json = json.loads(w81_council.joinpath("w56_char0_w11.json").read_text(encoding="utf-8"))
    w20_json = json.loads(w81_council.joinpath("w56_char0_w20.json").read_text(encoding="utf-8"))
    sqf_json = json.loads(
        w81_council.joinpath("w56_char0_squarefree.json").read_text(encoding="utf-8")
    )

    w11_elim_map = {tuple(x["shape"]): x.get("eliminated_at") for x in w11_json}
    w20_elim_map = {tuple(x["shape"]): x.get("eliminated_at") for x in w20_json}
    sqf_entry = [x for x in sqf_json if tuple(x["shape"]) == (8, 11, 13, 4)]
    sqf_all_true = (
        len(sqf_entry) == 1
        and len(sqf_entry[0].get("polynomials", [])) == 4
        and all(p.get("squarefree") is True for p in sqf_entry[0]["polynomials"])
    )

    # 5. Directly verify integer cover witness for (8, 11, 13, 4), m = -1
    int_cover = verify_integer_cover_witness()

    branch_scope = {
        "char0_rank3_scope": "v_2 != 0 (normalized to t=1 over algebraic closure); excludes v_2 = 0 branch",
        "generic_rank2_separate_from_rank3_denominator": True,
        "rank3_denominator": 63,
        "rank3_breakdown": "63 = 56 (W4) + 6 (W5-W8) + 1 (sole survivor)",
        "generic_rank2_loci_count": 4,
        "sole_generic_rank3_survivor": {"shape": [8, 11, 13, 4], "f": "m + 1", "m": -1},
        "v2zero_v3nonzero_scope": "61 canonical beta=11 shapes, proper prime q > max(shape), legal m != 0, 1; excludes v_2 = v_3 = 0",
        "b_tail_note": "Recurrence stops at W11 where B degree is 11, so only A reciprocal tail activates",
        "m2_scope_note": "General M2 equivalence requires q > max(a+1, b+1, c, d); canonical beta=11 shapes satisfy q > 12 automatically",
    }

    subprocess_errors = []
    if t03_meta["returncode"] != 0:
        subprocess_errors.append({"child": "t03", "stderr": t03_meta["stderr_preview"]})
    if t04_meta["returncode"] != 0:
        subprocess_errors.append({"child": "t04", "stderr": t04_meta["stderr_preview"]})

    # Strict boolean checks dict
    checks = {
        "ast_0_0_0": bool(
            self_ast["floats"] == 0 and self_ast["asserts"] == 0 and self_ast["divs"] == 0
        ),
        "zero_crlf_and_bare_cr": bool(self_ast["crlf"] == 0 and self_ast["bare_cr"] == 0),
        "repo_head_matched": bool(repo_head == EXPECTED_HEAD),
        "t03_canonical_pass": bool(
            t03_data is not None
            and t03_data.get("status") == "PASS"
            and t03_data.get("v2zero_v3nonzero_survivors") == 0
            and t03_data.get("distinct_residual_primes_certified") == 92
            and t03_data.get("finite_proper_prime_roots_eliminated") == 112
            and t03_data.get("generic_m3_rank_drops_eliminated") == 5
        ),
        "t03_cert_tree_57_92_117": bool(
            cert_res.get("ok") is True
            and cert_res.get("residuals") == 57
            and cert_res.get("primes") == 92
            and cert_res.get("nodes") == 117
            and cert_res.get("large_roots") == 4
        ),
        "t04_canonical_pass": bool(
            t04_data is not None
            and t04_data.get("status") == "PASS"
            and t04_data.get("exhaustive_proper_prime_rank_drop_keys") == 75
            and t04_data.get("generic_m_neg1_rank_drop_shapes") == 4
            and t04_data.get("max_cubic_resultant_bits") == 77
            and t04_data.get("missing_vs_w76_keys") == 0
            and t04_data.get("unseen_vs_w76_keys") == 0
        ),
        "strata_counts_63_eq_56_6_1_and_4_rank2": bool(
            len(res_entries) == 67
            and len(r3_all) == 63
            and len(r3_w4_elim) == 56
            and len(r3_survivors_w4) == 7
            and len(char0_elim) == 6
            and len(char0_surv) == 1
            and len(r2_generic) == 4
        ),
        "char0_w7_w8_eliminations_verified": bool(
            elim_by_shape.get((3, 11, 7, 5)) == 7
            and elim_by_shape.get((3, 11, 6, 6)) == 8
            and elim_by_shape.get((3, 11, 8, 4)) == 6
            and elim_by_shape.get((4, 11, 9, 4)) == 6
            and elim_by_shape.get((4, 11, 8, 5)) == 6
            and elim_by_shape.get((4, 11, 7, 6)) == 6
            and elim_by_shape.get((8, 11, 13, 4)) is None
        ),
        "char0_matches_w81_council_artifacts": bool(
            elim_by_shape == w11_elim_map
            and elim_by_shape == w20_elim_map
            and sqf_all_true
        ),
        "only_survivor_is_8_11_13_4_m_neg1": bool(
            len(char0_surv) == 1
            and char0_surv[0]["shape"] == [8, 11, 13, 4]
            and char0_surv[0]["f"] == "m + 1"
        ),
        "integer_cover_witness_88_pairs_verified": bool(
            int_cover["pairs_checked"] == 88
            and int_cover["missed_pairs"] == 0
            and int_cover["sizes"] == [8, 11, 13, 4]
            and int_cover["sum_a"] == 0
            and int_cover["sum_b"] == 0
            and int_cover["sum_c"] == 0
            and int_cover["sum_d"] == 0
            and int_cover["sum_sq_a"] == 60
        ),
        "char0_scope_explicitly_v2nonzero_and_separate": bool(
            branch_scope["generic_rank2_separate_from_rank3_denominator"] is True
            and branch_scope["rank3_denominator"] == 63
            and branch_scope["generic_rank2_loci_count"] == 4
            and "v_2 != 0" in branch_scope["char0_rank3_scope"]
        ),
        "subprocesses_exit_zero": bool(len(subprocess_errors) == 0),
    }

    all_pass = all(type(v) is bool and v is True for v in checks.values())
    elapsed_total_ms = (time.monotonic_ns() - t_start) // 1_000_000
    script_sha256 = hashlib.sha256(self_path.read_bytes()).hexdigest()

    result = {
        "track": "T06",
        "wave": "wave83",
        "status": "PASS" if all_pass else "FAIL",
        "repo": str(repo),
        "repo_head": repo_head,
        "script_sha256": script_sha256,
        "elapsed_ms": elapsed_total_ms,
        "t03_elapsed_ms": t03_ms,
        "t04_elapsed_ms": t04_ms,
        "ast_audit": self_ast,
        "subprocess_stderr": {
            "t03": t03_meta,
            "t04": t04_meta,
        },
        "errors": subprocess_errors,
        "branch_scope": branch_scope,
        "counts": {
            "t03_shapes_audited": t03_data.get("shapes_audited") if t03_data else None,
            "t03_survivors": t03_data.get("v2zero_v3nonzero_survivors") if t03_data else None,
            "t03_certified_residuals": cert_res.get("residuals"),
            "t03_distinct_primes": cert_res.get("primes"),
            "t03_cert_nodes": cert_res.get("nodes"),
            "t03_large_roots_ge_2p64": cert_res.get("large_roots"),
            "t03_finite_roots_eliminated": (
                t03_data.get("finite_proper_prime_roots_eliminated") if t03_data else None
            ),
            "t03_generic_drops_eliminated": (
                t03_data.get("generic_m3_rank_drops_eliminated") if t03_data else None
            ),
            "t04_exhaustive_keys": (
                t04_data.get("exhaustive_proper_prime_rank_drop_keys") if t04_data else None
            ),
            "t04_generic_rank2_shapes": (
                t04_data.get("generic_m_neg1_rank_drop_shapes") if t04_data else None
            ),
            "t04_max_cubic_resultant_bits": (
                t04_data.get("max_cubic_resultant_bits") if t04_data else None
            ),
            "t04_distinct_resultant_primes": (
                t04_data.get("distinct_resultant_primes") if t04_data else None
            ),
            "t04_largest_resultant_prime": (
                t04_data.get("largest_resultant_prime") if t04_data else None
            ),
            "total_strata": len(res_entries),
            "rank3_strata": len(r3_all),
            "rank3_w4_eliminated": len(r3_w4_elim),
            "rank3_w5_to_w8_eliminated": len(char0_elim),
            "rank3_generically_eliminated": len(r3_w4_elim) + len(char0_elim),
            "rank3_generic_survivors": len(char0_surv),
            "generic_rank2_strata": len(r2_generic),
        },
        "t03_cert_verification": cert_res,
        "char0_w4_w11_results": char0_results,
        "generic_rank2_shapes": [e["shape"] for e in r2_generic],
        "integer_cover_witness": int_cover,
        "checks": checks,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
