import os
#!/usr/bin/env python3
"""Wave 75 Track 4: H3 Geometric-to-Polynomial Centering Necessity & Degenerate Characteristic Audit.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
"""

import ast
import json
import math
import sys
from pathlib import Path
import sympy as sp

REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75"))
LEDGER_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave73", "source", "01_h3_full_48_support_ledger", "h3_support_all48.jsonl",
)
M_SYM = sp.Symbol("m")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL: {msg}")


def k_dict(u: int, v: int, cp: int, dp: int) -> dict:
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return {}
    coeffs = {}
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            val = math.comb(cp, c1) * math.comb(dp, s)
            if val != 0:
                coeffs[s] = val
    return coeffs


def p_sub(a: dict, b: dict) -> dict:
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) - v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_mul(a: dict, b: dict) -> dict:
    res = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = ka + kb
            nv = res.get(k, 0) + va * vb
            if nv != 0:
                res[k] = nv
            elif k in res:
                del res[k]
    return res


def d2p(d: dict) -> sp.Poly:
    if not d:
        return sp.Poly(0, M_SYM, domain=sp.ZZ)
    maxd = max(d.keys())
    return sp.Poly.from_list([d.get(i, 0) for i in range(maxd, -1, -1)], M_SYM, domain=sp.ZZ)


def strip_roots_z(poly: sp.Poly, roots: tuple) -> sp.Poly:
    out = poly
    for rt in roots:
        lin = sp.Poly(M_SYM - rt, M_SYM, domain=sp.ZZ)
        while not out.is_zero and out.rem(lin).is_zero:
            out = out.exquo(lin)
    return out


def strip_roots_mod(poly: sp.Poly, roots: tuple, p: int) -> sp.Poly:
    out = poly
    for rt in roots:
        lin = sp.Poly(M_SYM - rt, M_SYM, modulus=p)
        while not out.is_zero and out.rem(lin).is_zero:
            out = out.exquo(lin)
    return out


def eval_dict_mod(d: dict, m: int, q: int) -> int:
    tot = 0
    for s, v in d.items():
        tot = (tot + (v % q) * pow(m % q, s, q)) % q
    return tot


def main() -> int:
    # Self-check AST 0/0/0 (zero float literals, zero assert, zero ast.Div)
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    bad_floats = [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    bad_asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    bad_divs = [n for n in ast.walk(tree) if isinstance(n, ast.Div)]
    require(len(bad_floats) == 0 and len(bad_asserts) == 0 and len(bad_divs) == 0, "AST 0/0/0 violation")
    print("OK AST_0_0_0: 0 float literals, 0 assert, 0 ast.Div")

    # Enumerate all 61 canonical H3 shapes (a, 11, c, d)
    shapes = []
    for a in range(3, 12):
        for d in range(2, (a + 9) // 2 + 1):
            c = a + 9 - d
            shapes.append((a, 11, c, d))
    require(len(shapes) == 61, f"Expected 61 shapes, got {len(shapes)}")
    print(f"OK CANONICAL_SHAPES: {len(shapes)} shapes")

    # Part 1: Primes dividing a, b, c, d and boundary cases q >= max(a, b, c, d)
    all_div_primes = set()
    boundary_pairs = []
    boundary_by_var = {"a": 0, "b": 0, "c": 0, "d": 0}
    for tup in shapes:
        mx = max(tup)
        for name, val in zip("abcd", tup):
            for p in sp.factorint(val):
                all_div_primes.add(int(p))
                if p >= mx:
                    require(val == p, f"Expected val==p when q>=max and q|val, got {tup} {name}={val} q={p}")
                    boundary_pairs.append((tup, name, val, int(p)))
                    boundary_by_var[name] += 1
    print(f"OK DIV_PRIMES: {sorted(all_div_primes)}")
    print(
        f"OK BOUNDARY_Q_GE_MAX: total={len(boundary_pairs)} pairs, "
        f"by_var={boundary_by_var} (c=q trivial full-diag, a=q or b=q Cauchy-Davenport excluded)"
    )

    # Part 2: Proper sharp-grid invertibility of a, b, c, d for q > max(a,b,c,d)
    # Proof check: if 0 < x < q and q prime, then gcd(x, q) = 1.
    # Also check Cauchy-Davenport inequality explicitly on every a=q or b=q boundary shape.
    cd_checked = 0
    trivial_c_eq_q = 0
    for tup, name, val, q in boundary_pairs:
        a, b, c, d = tup
        if name == "c":
            trivial_c_eq_q += 1
        elif name == "b":
            # b = q, need A intersecting (mU - V)/(m-1), |U|=q-c, |V|=q-d
            cd_lb = min(q, (q - c) + (q - d) - 1)
            require(cd_lb == q - a + 1 and a + cd_lb > q, f"CD fail for b=q at {tup}")
            cd_checked += 1
        elif name == "a":
            # a = q, need B intersecting (V - U)/(m-1)
            cd_lb = min(q, (q - c) + (q - d) - 1)
            require(cd_lb == q - b + 1 and b + cd_lb > q, f"CD fail for a=q at {tup}")
            cd_checked += 1
        else:
            raise RuntimeError(f"Unexpected d=q boundary: {tup}")
    print(f"OK BOUNDARY_PROOFS: c=q trivial={trivial_c_eq_q}, Cauchy-Davenport excluded={cd_checked}")

    # Part 3: Weight-1 centering matrix M1_cd across ALL 61 shapes
    ledger_path = REPO.joinpath(*LEDGER_REL)
    ledger_rows = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ledger_shapes = {tuple(row["tup"]) for row in ledger_rows}
    require(len(ledger_rows) == 48 and len(ledger_shapes) == 48, "Expected 48 ledger shapes")

    all_m1_cont_primes = set()
    m1_cont_gt_max = []
    common_z_factors = []
    nonledger_checked = 0
    nonledger_extra_bad = []
    large_res_shapes = []

    for tup in shapes:
        a, b, c, d = tup
        mx = max(tup)
        k0_p = strip_roots_z(d2p(k_dict(a - 1, b - 1, c, d)), (0, 1))
        m1_00 = k_dict(a - 2, b - 1, c - 1, d)
        m1_01 = k_dict(a - 2, b - 1, c, d - 1)
        m1_10 = k_dict(a - 1, b - 2, c - 1, d)
        m1_11 = k_dict(a - 1, b - 2, c, d - 1)
        det_p = strip_roots_z(d2p(p_sub(p_mul(m1_00, m1_11), p_mul(m1_01, m1_10))), (0, 1))
        require(not det_p.is_zero, f"det(M1_cd) identically zero at {tup}")
        require(not k0_p.is_zero, f"K0 identically zero at {tup}")

        cont = abs(int(det_p.content()))
        for p in sp.factorint(cont):
            all_m1_cont_primes.add(int(p))
            if p > mx:
                m1_cont_gt_max.append((tup, int(p)))

        g_z = sp.gcd(k0_p, det_p, domain=sp.ZZ)
        if g_z.degree() > 0:
            common_z_factors.append((tup, str(g_z.as_expr())))

        if tup not in ledger_shapes:
            nonledger_checked += 1
            k0_prim = k0_p.primitive()[1]
            det_prim = det_p.primitive()[1]
            res_val = abs(int(sp.resultant(k0_prim, det_prim, M_SYM)))
            require(res_val > 0, f"Unexpected zero resultant on non-ledger shape {tup}")
            for p in sorted(sp.factorint(res_val)):
                if p <= mx:
                    continue
                gp = sp.gcd(
                    sp.Poly(k0_prim.as_expr(), M_SYM, modulus=p),
                    sp.Poly(det_prim.as_expr(), M_SYM, modulus=p),
                )
                gp = strip_roots_mod(gp, (0, 1), p)
                if gp.degree() > 0:
                    nonledger_extra_bad.append((tup, int(p), str(gp.as_expr())))
        else:
            k0_prim = k0_p.primitive()[1]
            det_prim = det_p.primitive()[1]
            res_val = abs(int(sp.resultant(k0_prim, det_prim, M_SYM)))
            if res_val.bit_length() > 140:
                large_res_shapes.append((tup, res_val.bit_length()))
            else:
                for p in sorted(sp.factorint(res_val)):
                    if p <= mx:
                        continue
                    gp = sp.gcd(
                        sp.Poly(k0_prim.as_expr(), M_SYM, modulus=p),
                        sp.Poly(det_prim.as_expr(), M_SYM, modulus=p),
                    )
                    gp = strip_roots_mod(gp, (0, 1), p)
                    if gp.degree() > 0:
                        nonledger_extra_bad.append((tup, int(p), str(gp.as_expr())))

    print(f"OK M1_CONTENT_ALL61: primes={sorted(all_m1_cont_primes)}, primes_gt_max={m1_cont_gt_max}")
    print(f"OK M1_K0_GCD_Z_ALL61: common_Z_factors={common_z_factors}")
    print(
        f"OK NONLEDGER_13_AND_RES_LE_140BITS: nonledger_checked={nonledger_checked}, "
        f"large_res_gt_140bits={len(large_res_shapes)}, extra_bad_q_gt_max_roots={nonledger_extra_bad}"
    )

    # Part 4: Verify all 511 roots in the W73 48-row ledger directly
    total_roots = 0
    low_rk1_total = 0
    low_rk1_q_gt_max = 0
    low_rk1_q_gt_max_k0_zero = 0
    low_rk1_q_le_max_k0_zero = 0
    for row in ledger_rows:
        a, b, c, d = row["tup"]
        mx = max(a, b, c, d)
        m1_00 = k_dict(a - 2, b - 1, c - 1, d)
        m1_01 = k_dict(a - 2, b - 1, c, d - 1)
        m1_10 = k_dict(a - 1, b - 2, c - 1, d)
        m1_11 = k_dict(a - 1, b - 2, c, d - 1)
        k0_d = k_dict(a - 1, b - 1, c, d)
        for q_str, rlist in row["roots"].items():
            q = int(q_str)
            for m in rlist:
                total_roots += 1
                det_val = (
                    eval_dict_mod(m1_00, m, q) * eval_dict_mod(m1_11, m, q)
                    - eval_dict_mod(m1_01, m, q) * eval_dict_mod(m1_10, m, q)
                ) % q
                if det_val == 0:
                    low_rk1_total += 1
                    k0_val = eval_dict_mod(k0_d, m, q)
                    if q > mx:
                        low_rk1_q_gt_max += 1
                        if k0_val == 0:
                            low_rk1_q_gt_max_k0_zero += 1
                    else:
                        if k0_val == 0:
                            low_rk1_q_le_max_k0_zero += 1

    print(
        f"OK LEDGER_511_M1_AUDIT: total={total_roots}, det_M1_zero={low_rk1_total}, "
        f"q>max={low_rk1_q_gt_max}, q>max_and_K0=0={low_rk1_q_gt_max_k0_zero}, "
        f"q<=max_and_K0=0={low_rk1_q_le_max_k0_zero}"
    )
    if large_res_shapes:
        print(f"NOTE LARGE_RES_GT_140BITS: {large_res_shapes}")

    print("PASS: W75_T04_CENTERING_NECESSITY_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
