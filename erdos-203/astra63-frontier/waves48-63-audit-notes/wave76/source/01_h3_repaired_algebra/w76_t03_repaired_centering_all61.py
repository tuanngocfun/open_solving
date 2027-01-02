#!/usr/bin/env python3
"""Wave 76 Track 3: Repaired H3 T04 Centering Necessity & All-61 Resultant Audit.

AST 0/0/0 compliant: zero float literals, zero assert, zero ast.Div.
Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w76).
Fail-closed: raises RuntimeError on any unexpected condition or unverified cofactor.
"""

import ast
import json
import math
import os
from pathlib import Path
import sympy as sp

REPO = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76"))
LEDGER_REL = (
    "erdos-203", "astra63-frontier", "waves48-63-audit-notes",
    "wave73", "source", "01_h3_full_48_support_ledger", "h3_support_all48.jsonl",
)
M_SYM = sp.Symbol("m")

LARGE_RES_EXPECTED = (
    (8, 11, 10, 7),
    (9, 11, 10, 8),
    (9, 11, 9, 9),
    (10, 11, 11, 8),
    (10, 11, 10, 9),
    (11, 11, 12, 8),
    (11, 11, 11, 9),
    (11, 11, 10, 10),
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAIL: {msg}")


def is_prime_trial(q: int) -> bool:
    if q < 2:
        return False
    return all(q % p != 0 for p in range(2, math.isqrt(q) + 1))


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


def eval_poly_mod(poly: sp.Poly, m: int, q: int) -> int:
    tot = 0
    for c in poly.all_coeffs():
        tot = (tot * m + int(c)) % q
    return tot


def check_ast_zero_zero_zero(path: Path) -> None:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src)
    bad_floats = [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    bad_asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    bad_divs = [n for n in ast.walk(tree) if isinstance(n, ast.Div)]
    require(len(bad_floats) == 0, f"AST float literals found: {len(bad_floats)}")
    require(len(bad_asserts) == 0, f"AST assert nodes found: {len(bad_asserts)}")
    require(len(bad_divs) == 0, f"AST ast.Div nodes found: {len(bad_divs)}")
    print("OK AST_0_0_0: 0 float literals, 0 assert, 0 ast.Div")


def main() -> int:
    check_ast_zero_zero_zero(Path(__file__))

    # Enumerate all 61 canonical H3 shapes (a, 11, c, d)
    shapes = []
    for a in range(3, 12):
        for d in range(2, (a + 9) // 2 + 1):
            c = a + 9 - d
            shapes.append((a, 11, c, d))
    require(len(shapes) == 61, f"Expected 61 shapes, got {len(shapes)}")
    print(f"OK CANONICAL_SHAPES: {len(shapes)} shapes")

    # Part 1: Deduplicated boundary pairs q = max(shape) prime
    all_div_primes = set()
    variable_incidences = 0
    var_inc_by_name = {"a": 0, "b": 0, "c": 0, "d": 0}
    distinct_pairs = []
    trivial_full_diag = []
    overlaps = []
    cd_exclusions = []

    for tup in shapes:
        a, b, c, d = tup
        mx = max(tup)
        for name, val in zip("abcd", tup):
            for p in sp.factorint(val):
                all_div_primes.add(int(p))
                if p >= mx:
                    require(val == p, f"Expected val==p when q>=max and q|val, got {tup} {name}={val} q={p}")
                    variable_incidences += 1
                    var_inc_by_name[name] += 1

        q = mx
        if not is_prime_trial(q):
            continue
        distinct_pairs.append((tup, q))
        if c == q:
            trivial_full_diag.append((tup, q))
            if a == q or b == q:
                overlaps.append((tup, q))
        else:
            require(d < q and c < q and (a == q or b == q), f"Unexpected boundary geometry: {tup} q={q}")
            u_sz = q - c
            v_sz = q - d
            require(u_sz > 0 and v_sz > 0, f"Empty CD complement set at {tup} q={q}")
            lower = min(q, u_sz + v_sz - 1)
            if b == q:
                require(lower == q - a + 1 and a + lower > q, f"CD fail for b=q at {tup} lower={lower}")
            if a == q:
                require(lower == q - b + 1 and b + lower > q, f"CD fail for a=q at {tup} lower={lower}")
            cd_exclusions.append((tup, q))

    require(len(distinct_pairs) == 41, f"Expected 41 distinct boundary pairs, got {len(distinct_pairs)}")
    require(len(trivial_full_diag) == 16, f"Expected 16 trivial full-diagonal pairs, got {len(trivial_full_diag)}")
    require(len(cd_exclusions) == 25, f"Expected 25 CD exclusions, got {len(cd_exclusions)}")
    require(len(overlaps) == 8, f"Expected 8 full-diag overlaps with a=q or b=q, got {len(overlaps)}")
    require(variable_incidences == 51, f"Expected 51 variable incidences, got {variable_incidences}")

    print(f"OK DIV_PRIMES: {sorted(all_div_primes)}")
    print(
        f"OK BOUNDARY_DEDUP: distinct_pairs={len(distinct_pairs)} "
        f"(trivial_full_diagonal={len(trivial_full_diag)}, CD_nonempty_exclusions={len(cd_exclusions)}, "
        f"overlaps_c_eq_q_and_ab_eq_q={len(overlaps)}), "
        f"variable_incidences={variable_incidences} by_var={var_inc_by_name}"
    )
    print(f"OK BOUNDARY_OVERLAPS: {overlaps}")

    # Part 2: Weight-1 centering matrix M1_CD across ALL 61 shapes (NO 140-bit skip!)
    ledger_path = REPO.joinpath(*LEDGER_REL)
    require(ledger_path.is_file(), f"Missing ledger file: {ledger_path}")
    ledger_rows = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ledger_shapes = {tuple(row["tup"]) for row in ledger_rows}
    require(len(ledger_rows) == 48 and len(ledger_shapes) == 48, "Expected 48 ledger shapes")

    all_m1_cont_primes = set()
    m1_cont_gt_max = []
    common_z_factors = []
    lc_gcd_gt_max = []
    bad_q_gt_max_roots = []
    large_res_seen = []
    large_res_details = []
    max_res_bits = 0
    total_q_gt_max_res_primes = 0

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

        det_cont, det_prim = det_p.primitive()
        det_cont = abs(int(det_cont))
        for p in sp.factorint(det_cont):
            all_m1_cont_primes.add(int(p))
            if p > mx:
                m1_cont_gt_max.append((tup, int(p)))

        k0_cont, k0_prim = k0_p.primitive()
        k0_cont = abs(int(k0_cont))

        g_z = sp.gcd(k0_prim, det_prim, domain=sp.ZZ)
        if g_z.degree() > 0:
            common_z_factors.append((tup, str(g_z.as_expr())))

        # Common leading-coefficient primes (infinity check for Res_m)
        lc_gcd = math.gcd(abs(int(k0_prim.LC())), abs(int(det_prim.LC())))
        for p in sp.factorint(lc_gcd):
            if p > mx:
                lc_gcd_gt_max.append((tup, int(p)))

        # Exact resultant across ALL 61 shapes
        res_val = abs(int(sp.resultant(k0_prim, det_prim, M_SYM)))
        require(res_val > 0, f"Unexpected zero resultant at {tup}")
        res_bits = res_val.bit_length()
        if res_bits > max_res_bits:
            max_res_bits = res_bits

        # Strip small prime factors <= max(a, b, c, d)
        cof = res_val
        small_facs = {}
        for p in sp.primerange(2, mx + 1):
            e = 0
            while cof % p == 0:
                cof //= p
                e += 1
            if e > 0:
                small_facs[int(p)] = e

        # Factor remaining cofactor completely and certify product & primality
        if cof == 1:
            cof_facs = {}
        else:
            cof_facs = {int(p): int(e) for p, e in sp.factorint(cof).items()}
            prod_check = 1
            for p, e in cof_facs.items():
                require(p > mx, f"Prime {p} <= max={mx} left in cofactor at {tup}")
                require(sp.isprime(p), f"Non-prime factor {p} in factorint at {tup}")
                prod_check *= p ** e
            require(prod_check == cof, f"Factorization product mismatch at {tup}: {prod_check} != {cof}")

        is_large = res_bits > 140
        if is_large:
            large_res_seen.append(tup)
            per_q = []

        for p in sorted(cof_facs):
            total_q_gt_max_res_primes += 1
            gp = sp.gcd(
                sp.Poly(k0_prim.as_expr(), M_SYM, modulus=p),
                sp.Poly(det_prim.as_expr(), M_SYM, modulus=p),
            )
            gp_stripped = strip_roots_mod(gp, (0, 1), p)
            if gp_stripped.degree() > 0:
                bad_q_gt_max_roots.append((tup, p, str(gp_stripped.as_expr())))
            if is_large:
                # Direct brute-force cross-check over all m in F_p \ {0, 1}
                bf_roots = []
                for m_val in range(2, p):
                    if eval_poly_mod(k0_prim, m_val, p) == 0 and eval_poly_mod(det_prim, m_val, p) == 0:
                        bf_roots.append(m_val)
                require(len(bf_roots) == 0, f"Direct F_{p} common root found at {tup}: {bf_roots}")
                per_q.append((p, cof_facs[p], gp.degree(), str(gp_stripped.as_expr()), len(bf_roots)))

        if is_large:
            large_res_details.append({
                "tup": tup,
                "max": mx,
                "k0_cont": k0_cont,
                "det_cont": det_cont,
                "raw_res_bits": res_bits,
                "small_le_max": small_facs,
                "cof": cof,
                "cof_bits": cof.bit_length(),
                "cof_facs": cof_facs,
                "q_checks": per_q,
            })

    require(len(m1_cont_gt_max) == 0, f"M1 content primes > max found: {m1_cont_gt_max}")
    require(len(common_z_factors) == 0, f"Common ZZ[m] factors found: {common_z_factors}")
    require(len(lc_gcd_gt_max) == 0, f"Common LC primes > max found: {lc_gcd_gt_max}")
    require(len(bad_q_gt_max_roots) == 0, f"Proper q > max common roots found: {bad_q_gt_max_roots}")
    require(tuple(large_res_seen) == LARGE_RES_EXPECTED, f"Large res set mismatch: {large_res_seen}")

    print(f"OK M1_CONTENT_ALL61: primes={sorted(all_m1_cont_primes)}, primes_gt_max={m1_cont_gt_max}")
    print(f"OK M1_K0_GCD_Z_ALL61: common_Z_factors={common_z_factors}")
    print(f"OK M1_K0_LC_GCD_GT_MAX_ALL61: {lc_gcd_gt_max}")
    print(
        f"OK ALL61_EXACT_RESULTANTS: checked=61, large_gt_140bits={len(large_res_seen)}, "
        f"max_res_bits={max_res_bits}, q_gt_max_primes_checked={total_q_gt_max_res_primes}, "
        f"bad_q_gt_max_roots={bad_q_gt_max_roots}"
    )

    print("OK LARGE_8_RESULTANTS_CLOSED:")
    for item in large_res_details:
        print(
            f"  {item['tup']} bits={item['raw_res_bits']} max={item['max']} "
            f"cof={item['cof']} ({item['cof_bits']}b) facs={item['cof_facs']} "
            f"q_checks={item['q_checks']}"
        )

    # Part 3: Verify all 511 roots in the W73 48-row ledger directly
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

    require(total_roots == 511, f"Expected 511 ledger roots, got {total_roots}")
    require(low_rk1_total == 172, f"Expected 172 det_M1=0 roots, got {low_rk1_total}")
    require(low_rk1_q_gt_max == 121, f"Expected 121 q>max det_M1=0 roots, got {low_rk1_q_gt_max}")
    require(low_rk1_q_gt_max_k0_zero == 0, f"Expected 0 q>max K0=0 det_M1=0 roots, got {low_rk1_q_gt_max_k0_zero}")
    require(low_rk1_q_le_max_k0_zero == 40, f"Expected 40 q<=max K0=0 det_M1=0 roots, got {low_rk1_q_le_max_k0_zero}")

    print(
        f"OK LEDGER_511_M1_AUDIT: total={total_roots}, det_M1_zero={low_rk1_total}, "
        f"q>max={low_rk1_q_gt_max}, q>max_and_K0=0={low_rk1_q_gt_max_k0_zero}, "
        f"q<=max_and_K0=0={low_rk1_q_le_max_k0_zero}"
    )

    print("PASS: W76_T03_REPAIRED_CENTERING_ALL61_VERIFIED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
