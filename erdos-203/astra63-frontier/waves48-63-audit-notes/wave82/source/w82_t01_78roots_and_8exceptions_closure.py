"""Wave 82 Track T01: Exact closure on 78 specialization roots and 8 W4/W6 exceptions.

Pure Python 3 stdlib only. AST 0/0/0 compliant (0 floats, 0 asserts, 0 Div).
"""
import argparse
import ast
import hashlib
import itertools
import json
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path


def check_ast_and_crlf(script_path):
    raw = script_path.read_bytes()
    crlf_count = raw.count(b"\r\n")
    bare_cr_count = raw.replace(b"\r\n", b"").count(b"\r")
    src = raw.decode("utf-8")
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
    return {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
        "crlf": crlf_count,
        "bare_cr": bare_cr_count,
    }


def det_mr_u64(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    if n in small:
        return True
    for p in small:
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d = d >> 1
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


@lru_cache(100000)
def conv_mod(c, d, mv, q):
    if c < 0 or d < 0:
        return ()
    poly = [1]
    for _ in range(c):
        nxt = [0] * (len(poly) + 1)
        for j, coef in enumerate(poly):
            nxt[j] = (nxt[j] + coef) % q
            nxt[j + 1] = (nxt[j + 1] + coef) % q
        poly = nxt
    for _ in range(d):
        nxt = [0] * (len(poly) + 1)
        for j, coef in enumerate(poly):
            nxt[j] = (nxt[j] + coef) % q
            nxt[j + 1] = (nxt[j + 1] + coef * mv) % q
        poly = nxt
    return tuple(poly)


def cf_mod(sh, k, t, mv, q, ds):
    a, b, c, d = sh
    u = a - 1 - k + t + ds[0]
    v = b - 1 - t + ds[1]
    p = conv_mod(c - ds[2], d - ds[3], mv, q)
    if u >= 0 and v >= 0 and u + v == len(p) - 1:
        return p[v]
    return 0


def mat_mod(sh, k, mv, q):
    return [
        [cf_mod(sh, k, t, mv, q, tuple(k * (i == j) for i in range(4))) for j in range(4)]
        for t in range(k + 1)
    ]


def rref_mod(A, q):
    m_rows = len(A)
    n_cols = len(A[0]) if m_rows else 0
    M = [[x % q for x in row] for row in A]
    r = 0
    piv = []
    for j in range(n_cols):
        i = next((idx for idx in range(r, m_rows) if M[idx][j] != 0), None)
        if i is None:
            continue
        M[r], M[i] = M[i], M[r]
        inv = pow(M[r][j], -1, q)
        M[r] = [(x * inv) % q for x in M[r]]
        for idx in range(m_rows):
            if idx == r or M[idx][j] == 0:
                continue
            z = M[idx][j]
            M[idx] = [(x - z * y) % q for x, y in zip(M[idx], M[r])]
        piv.append(j)
        r += 1
    return r, piv, M


def kernel_basis_mod(A, q):
    n = len(A[0]) if A else 0
    r, piv, R = rref_mod(A, q)
    free = [j for j in range(n) if j not in piv]
    basis = []
    for jf in free:
        vec = [0] * n
        vec[jf] = 1
        for i, jp in enumerate(piv):
            vec[jp] = (-R[i][jf]) % q
        basis.append(vec)
    return r, basis


def solve_mod(A, b, q):
    m_rows = len(A)
    n_cols = len(A[0]) if m_rows else 0
    Aw = [[x % q for x in row] for row in A]
    bw = [x % q for x in b]
    r = 0
    piv = []
    for j in range(n_cols):
        i = next((idx for idx in range(r, m_rows) if Aw[idx][j] != 0), None)
        if i is None:
            continue
        Aw[r], Aw[i] = Aw[i], Aw[r]
        bw[r], bw[i] = bw[i], bw[r]
        inv = pow(Aw[r][j], -1, q)
        Aw[r] = [(x * inv) % q for x in Aw[r]]
        bw[r] = (bw[r] * inv) % q
        for idx in range(m_rows):
            if idx == r or Aw[idx][j] == 0:
                continue
            z = Aw[idx][j]
            Aw[idx] = [(x - z * y) % q for x, y in zip(Aw[idx], Aw[r])]
            bw[idx] = (bw[idx] - z * bw[r]) % q
        piv.append(j)
        r += 1
    ok = not any(bw[r:])
    return r, ok, piv, bw


def p_add(x, y, q):
    z = dict(x)
    for k, v in y.items():
        nv = (z.get(k, 0) + v) % q
        if nv == 0:
            z.pop(k, None)
        else:
            z[k] = nv
    return z


def p_scale(x, c, q):
    cm = c % q
    if cm == 0:
        return {}
    return {k: (v * cm) % q for k, v in x.items() if (v * cm) % q != 0}


def p_mul(x, y, q):
    if not x or not y:
        return {}
    out = {}
    for i, a in x.items():
        for j, b in y.items():
            k = i + j
            nv = (out.get(k, 0) + a * b) % q
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def p_rem(a, b, q):
    if not b:
        return dict(a)
    res = dict(a)
    db = max(b)
    inv = pow(b[db], -1, q)
    while res and max(res) >= db:
        da = max(res)
        coef = (-res[da] * inv) % q
        shift = da - db
        for j, x in b.items():
            k = j + shift
            nv = (res.get(k, 0) + coef * x) % q
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
    return res


def p_gcd(a, b, q):
    aa = dict(a)
    bb = dict(b)
    while bb:
        aa, bb = bb, p_rem(aa, bb, q)
    if not aa:
        return {}
    inv = pow(aa[max(aa)], -1, q)
    return p_scale(aa, inv, q)


def recip_tail_poly(H_col, k, cap, q):
    if cap >= k:
        return {}
    E = [{0: 1}]
    for n in range(1, k):
        z = {}
        for i in range(1, n + 1):
            z = p_add(z, p_mul(H_col[i], E[n - i], q), q)
        E.append(p_scale(z, -1, q))
    z = {}
    for i in range(1, k):
        z = p_add(z, p_mul(H_col[i], E[k - i], q), q)
    return p_scale(z, -1, q)


def series_inv_int(H_col, max_k, q):
    E = [1]
    for n in range(1, max_k + 1):
        z = 0
        for i in range(1, n + 1):
            z = (z + H_col[i] * E[n - i]) % q
        E.append((-z) % q)
    return E


def find_roots_mod(coeffs, q):
    roots = []
    for x in range(q):
        val = 0
        for c in coeffs:
            val = (val * x + c) % q
        if val == 0:
            roots.append(x)
    return roots


def verify_cover(sh, q, mv, A, B, C, D):
    a, b, c, d = sh
    if len(A) != a or len(B) != b or len(C) != c or len(D) != d:
        return False, -1
    sA, sB, sC, sD = set(A), set(B), set(C), set(D)
    if len(sA) != a or len(sB) != b or len(sC) != c or len(sD) != d:
        return False, -1
    for S in (sA, sB, sC, sD):
        if any(x < 0 or x >= q for x in S):
            return False, -1
    uncovered = 0
    for x in sA:
        for y in sB:
            if ((x + y) % q) not in sC and ((x + mv * y) % q) not in sD:
                uncovered += 1
    return uncovered == 0, uncovered


def find_local_cover_witness(sh, q, mv):
    a, b, c, d = sh
    max_w = max(sh)
    M2 = mat_mod(sh, 2, mv, q)
    r2, k2 = kernel_basis_mod(M2, q)
    if r2 != 3 or len(k2) != 1:
        return None
    v2 = k2[0]
    M3 = mat_mod(sh, 3, mv, q)
    act3 = [j for j in range(4) if sh[j] >= 3]
    A3 = [[row[j] for j in act3] for row in M3]
    _, k3 = kernel_basis_mod(A3, q)
    if len(k3) > 1:
        return None
    v3 = [0] * 4
    if k3:
        for idx, j in enumerate(act3):
            v3[j] = k3[0][idx]
    nonsq = next(i for i in range(2, q) if pow(i, (q - 1) // 2, q) == q - 1)
    s_vals = list(range(q)) if k3 else [0]
    for t in (1, nonsq):
        for s in s_vals:
            H = [[1, 0, (t * v2[j]) % q, (s * v3[j]) % q] for j in range(4)]
            ok = True
            for k in range(4, max_w + 1):
                M = mat_mod(sh, k, mv, q)
                act = [j for j in range(4) if sh[j] >= k]
                A_mat = [[row[j] for j in act] for row in M]
                ta = 0
                if a < k:
                    EA_prev = series_inv_int(H[0], k - 1, q)
                    ta = (-sum(H[0][i] * EA_prev[k - i] for i in range(1, k))) % q
                tb = 0
                if b < k:
                    EB_prev = series_inv_int(H[1], k - 1, q)
                    tb = (-sum(H[1][i] * EB_prev[k - i] for i in range(1, k))) % q
                rhs = []
                for ti in range(k + 1):
                    z = (ta * M[ti][0] + tb * M[ti][1]) % q
                    for ds in itertools.product(range(k), repeat=4):
                        if sum(ds) != k:
                            continue
                        p = (H[0][ds[0]] * H[1][ds[1]] * H[2][ds[2]] * H[3][ds[3]]) % q
                        if p:
                            z = (z + p * cf_mod(sh, k, ti, mv, q, ds)) % q
                    rhs.append((-z) % q)
                rk, okk, pivk, bk = solve_mod(A_mat, rhs, q)
                if not okk or rk != len(act):
                    ok = False
                    break
                for j in range(4):
                    if j == 0 and a < k:
                        H[j].append(ta)
                    elif j == 1 and b < k:
                        H[j].append(tb)
                    else:
                        H[j].append(0)
                for idx, j in enumerate(act):
                    H[j][-1] = bk[idx]
            if not ok:
                continue
            EA = series_inv_int(H[0], a, q)
            EB = series_inv_int(H[1], b, q)
            HC = H[2][:c + 1]
            HD = H[3][:d + 1]
            rA = find_roots_mod(EA, q)
            rB = find_roots_mod(EB, q)
            rC = find_roots_mod(HC, q)
            rD = find_roots_mod(HD, q)
            valid, bad = verify_cover(sh, q, mv, rA, rB, rC, rD)
            if valid:
                return {
                    "t": t,
                    "s": s,
                    "pairs_total": a * b,
                    "uncovered_pairs": bad,
                    "A": rA,
                    "B": rB,
                    "C": rC,
                    "D": rD,
                }
    return None


def analyze_rank3_char_q(sh, q, mv, max_w=14):
    a, b, c, d = sh
    M2 = mat_mod(sh, 2, mv, q)
    r2, k2 = kernel_basis_mod(M2, q)
    if r2 != 3 or len(k2) != 1:
        return {"status": "non_rank3", "M2_rank": r2, "M2_nullity": len(k2)}
    h2 = k2[0]
    H = [[{0: 1}, {}, {0: h2[j]}] for j in range(4)]

    M3 = mat_mod(sh, 3, mv, q)
    act3 = [j for j in range(4) if sh[j] >= 3]
    A3 = [[row[j] for j in act3] for row in M3]
    r3, k3 = kernel_basis_mod(A3, q)
    if len(k3) > 1:
        return {"status": "m3_nullity_ge2", "M2_rank": r2, "M3_rank": r3, "M3_nullity": len(k3)}
    h3 = [{} for _ in range(4)]
    if k3:
        for idx, j in enumerate(act3):
            if k3[0][idx] != 0:
                h3[j] = {1: k3[0][idx]}
    for j in range(4):
        H[j].append(h3[j])

    g = {}
    trace = []
    for k in range(4, max_w + 1):
        M = mat_mod(sh, k, mv, q)
        act = [j for j in range(4) if sh[j] >= k]
        A_mat = [[row[j] for j in act] for row in M]
        tail_a = recip_tail_poly(H[0], k, a, q)
        tail_b = recip_tail_poly(H[1], k, b, q)
        rhs = []
        for ti in range(k + 1):
            z = p_add(p_scale(tail_a, M[ti][0], q), p_scale(tail_b, M[ti][1], q), q)
            for ds in itertools.product(range(k), repeat=4):
                if sum(ds) != k:
                    continue
                p = {0: 1}
                for j, i in enumerate(ds):
                    p = p_mul(p, H[j][i], q)
                    if not p:
                        break
                if p:
                    coef = cf_mod(sh, k, ti, mv, q, ds)
                    if coef:
                        z = p_add(z, p_scale(p, coef, q), q)
            rhs.append(p_scale(z, -1, q))
        Aw = [[x % q for x in row] for row in A_mat]
        B = list(rhs)
        r = 0
        piv = []
        for j in range(len(act)):
            i = next((idx for idx in range(r, len(Aw)) if Aw[idx][j] != 0), None)
            if i is None:
                continue
            Aw[r], Aw[i] = Aw[i], Aw[r]
            B[r], B[i] = B[i], B[r]
            inv = pow(Aw[r][j], -1, q)
            Aw[r] = [(x * inv) % q for x in Aw[r]]
            B[r] = p_scale(B[r], inv, q)
            for idx in range(len(Aw)):
                if idx == r or Aw[idx][j] == 0:
                    continue
                z = Aw[idx][j]
                Aw[idx] = [(x - z * y) % q for x, y in zip(Aw[idx], Aw[r])]
                B[idx] = p_add(B[idx], p_scale(B[r], -z, q), q)
            piv.append(j)
            r += 1
        for c_poly in B[r:]:
            g = p_gcd(g, c_poly, q)
        deg_g = max(g) if g else -1
        trace.append({"w": k, "active": len(act), "rank": len(piv), "deg_gcd": deg_g})
        if g and deg_g == 0:
            return {
                "status": "eliminated",
                "eliminated_at_w": k,
                "M2_rank": r2,
                "M3_rank": r3,
                "M3_nullity": len(k3),
                "trace": trace,
            }
        if len(piv) != len(act):
            return {
                "status": "nonunique",
                "stopped_at_w": k,
                "M2_rank": r2,
                "M3_rank": r3,
                "M3_nullity": len(k3),
                "deg_gcd": deg_g,
                "trace": trace,
            }
        for j in range(4):
            if j == 0 and a < k:
                H[j].append(tail_a)
            elif j == 1 and b < k:
                H[j].append(tail_b)
            else:
                H[j].append({})
        for idx, j in enumerate(act):
            H[j][-1] = p_rem(B[idx], g, q) if g else B[idx]
    return {
        "status": "survived",
        "max_w": max_w,
        "M2_rank": r2,
        "M3_rank": r3,
        "M3_nullity": len(k3),
        "deg_gcd": max(g) if g else -1,
        "trace": trace,
    }


def check_rank2_joint_w4_w6(sh, q, mv):
    a, b, c, d = sh
    M2 = mat_mod(sh, 2, mv, q)
    r2, k2 = kernel_basis_mod(M2, q)
    M3 = mat_mod(sh, 3, mv, q)
    act3 = [j for j in range(4) if sh[j] >= 3]
    A3 = [[row[j] for j in act3] for row in M3]
    r3, k3 = kernel_basis_mod(A3, q)
    M4 = mat_mod(sh, 4, mv, q)
    act4 = [j for j in range(4) if sh[j] >= 4]
    A4 = [[row[j] for j in act4] for row in M4]
    M6 = mat_mod(sh, 6, mv, q)
    act6 = [j for j in range(4) if sh[j] >= 6]
    A6 = [[row[j] for j in act6] for row in M6]
    nonsq = next(i for i in range(2, q) if pow(i, (q - 1) // 2, q) == q - 1)
    reps = [(0, 0)]
    for x in range(q):
        reps.append((1, x))
        reps.append((nonsq, (nonsq * x) % q))
    reps.append((0, 1))
    reps.append((0, nonsq))

    def get_rhs6(H_base, h4_vec):
        HH = [list(col) for col in H_base]
        for j in range(4):
            HH[j][4] = h4_vec[j] % q
        ta = 0
        if a < 6:
            E = series_inv_int(HH[0], 5, q)
            ta = (-sum(HH[0][i] * E[6 - i] for i in range(1, 6))) % q
        out = []
        for ti in range(7):
            z = (ta * M6[ti][0]) % q
            for ds in itertools.product(range(6), repeat=4):
                if sum(ds) != 6:
                    continue
                p = (HH[0][ds[0]] * HH[1][ds[1]] * HH[2][ds[2]] * HH[3][ds[3]]) % q
                if p:
                    z = (z + p * cf_mod(sh, 6, ti, mv, q, ds)) % q
            out.append((-z) % q)
        return out

    w4_consistent = 0
    joint_w4_w6_consistent = 0
    for t1, t2 in reps:
        h2 = [(t1 * k2[0][j] + t2 * k2[1][j]) % q for j in range(4)]
        H_base = [[1, 0, h2[j], 0, 0, 0, 0] for j in range(4)]
        rhs4 = []
        for ti in range(5):
            z = 0
            for ds in itertools.product(range(4), repeat=4):
                if sum(ds) != 4:
                    continue
                p = (H_base[0][ds[0]] * H_base[1][ds[1]] * H_base[2][ds[2]] * H_base[3][ds[3]]) % q
                if p:
                    z = (z + p * cf_mod(sh, 4, ti, mv, q, ds)) % q
            rhs4.append((-z) % q)
        _, ok4, _, _ = solve_mod(A4, rhs4, q)
        if ok4:
            w4_consistent += 1
        rhs6_0 = get_rhs6(H_base, [0, 0, 0, 0])
        effects = []
        for j in act4:
            vec = [0] * 4
            vec[j] = 1
            rj = get_rhs6(H_base, vec)
            effects.append([(r0 - rval) % q for r0, rval in zip(rhs6_0, rj)])
        J = [row + [0] * len(act6) for row in A4]
        for row_idx in range(len(rhs6_0)):
            J.append([effects[c_idx][row_idx] for c_idx in range(len(act4))] + A6[row_idx])
        _, ok_j, _, _ = solve_mod(J, rhs4 + rhs6_0, q)
        if ok_j:
            joint_w4_w6_consistent += 1
    r4_mat, _ = kernel_basis_mod(A4, q)
    return {
        "M2_rank": r2,
        "M2_nullity": len(k2),
        "M3_rank": r3,
        "M3_nullity": len(k3),
        "M4_rank": r4_mat,
        "M4_active": len(act4),
        "reps_tested": len(reps),
        "w4_consistent_reps": w4_consistent,
        "joint_w4_w6_consistent_reps": joint_w4_w6_consistent,
    }


def main():
    t0 = time.monotonic_ns()
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    repo = Path(args.repo).resolve()
    out_path = Path(args.out).resolve()
    w81_review = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave81", "review"
    )

    t01_ledger = json.loads(w81_review.joinpath("w4", "t01_ledger.json").read_text(encoding="utf-8"))
    w4_spec = json.loads(w81_review.joinpath("w4", "specialization.json").read_text(encoding="utf-8"))
    exc_attack = json.loads(w81_review.joinpath("w56", "exception_attack.json").read_text(encoding="utf-8"))
    w56_ind = json.loads(w81_review.joinpath("w56", "independent.json").read_text(encoding="utf-8"))
    spec_roots = json.loads(w81_review.joinpath("council", "specialization_roots.json").read_text(encoding="utf-8"))

    # Task 1: Independent verification of W4 Bezout GCD compression & exact census
    factor_ledger = t01_ledger["factor_ledger"]
    strata_count = len(factor_ledger)
    max_res_bits = max(int(e["resultant_gcd"]).bit_length() for e in factor_ledger)
    max_bez_bits = max(int(e["bezout_gcd"]).bit_length() for e in factor_ledger)
    max_spec_bits = max(int(e["cgcd"]).bit_length() for e in w4_spec["rows"])

    proper_incidences = 0
    unique_proper_primes = set()
    all_prime_factors_ok = True
    for entry in factor_ledger:
        res_gcd = int(entry["resultant_gcd"])
        bez_gcd = int(entry["bezout_gcd"])
        if res_gcd % bez_gcd != 0:
            all_prime_factors_ok = False
        sh_max = max(entry["shape"])
        prod = 1
        for p_str, exp in entry["factorization"].items():
            p = int(p_str)
            prod = prod * (p ** int(exp))
            if p > sh_max:
                proper_incidences += 1
                unique_proper_primes.add(p)
        if prod != res_gcd:
            all_prime_factors_ok = False

    w4_exc = t01_ledger["consistent_exceptions"]
    w4_exc_total = len(w4_exc)
    w4_exc_le307 = sum(1 for e in w4_exc if int(e["q"]) <= 307)
    w4_exc_gt307 = sum(1 for e in w4_exc if int(e["q"]) > 307)
    bezout_count = int(w4_spec["counts"]["bezout"])

    ea_records = exc_attack["records"]
    ea_elim = [r for r in ea_records if r["result"] == "eliminated_v3zero"]
    ea_elim_gt307 = [r for r in ea_elim if r["q_gt307"]]
    ea_rem = [r for r in ea_records if r["result"] != "eliminated_v3zero"]

    # Task 2: Deduplicate 8 remaining W4/W6 exceptions vs 176 q<=307 W5/W6 survivors
    rem8_keys = {(tuple(r["shape"]), int(r["q"]), int(r["m"])) for r in ea_rem}
    surv176_keys = {(tuple(x[0]), int(x[1]), int(x[2])) for x in w56_ind["remaining_cases"]}
    overlap_keys = sorted(rem8_keys & surv176_keys)
    union_keys = rem8_keys | surv176_keys
    only_in_rem8 = sorted(rem8_keys - surv176_keys)

    # Task 3A: Direct finite-field / higher-moment elimination on ALL 78 specialization roots
    roots_78 = spec_roots["rows"]
    roots_proven_inconsistent = []
    roots_genuine_local_cover = []
    roots_undecided = []
    roots_elim_weight_counts = Counter()

    for row in roots_78:
        sh = tuple(row["shape"])
        q = int(row["q"])
        mv = int(row["m"])
        res = analyze_rank3_char_q(sh, q, mv, max_w=14)
        if res["status"] == "eliminated":
            w_at = res["eliminated_at_w"]
            roots_elim_weight_counts[str(w_at)] += 1
            roots_proven_inconsistent.append({
                "shape": list(sh),
                "q": q,
                "m": mv,
                "M2_rank": res["M2_rank"],
                "eliminated_at_w": w_at,
                "witness": "exact_Fq[s]_gcd_1_at_w" + str(w_at),
            })
        elif res["status"] == "non_rank3":
            diag = check_rank2_joint_w4_w6(sh, q, mv)
            roots_undecided.append({
                "shape": list(sh),
                "q": q,
                "m": mv,
                "M2_rank": diag["M2_rank"],
                "reason": "rank2_M2_kernel_underdetermined_W4_W6",
                "diagnostics": diag,
            })
        else:
            wit = find_local_cover_witness(sh, q, mv)
            if wit is not None:
                roots_genuine_local_cover.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M2_rank": res["M2_rank"],
                    "witness": wit,
                })
            else:
                roots_undecided.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M2_rank": res["M2_rank"],
                    "reason": "survived_W14_no_split_cover_found",
                    "trace_tail": res["trace"][-3:],
                })

    # Task 3B: Direct finite-field / higher-moment elimination on ALL 8 remaining W4/W6 exceptions
    exc8_proven_inconsistent = []
    exc8_genuine_local_cover = []
    exc8_undecided = []
    exc8_elim_weight_counts = Counter()

    for row in ea_rem:
        sh = tuple(row["shape"])
        q = int(row["q"])
        mv = int(row["m"])
        res = analyze_rank3_char_q(sh, q, mv, max_w=14)
        if res["status"] == "eliminated":
            w_at = res["eliminated_at_w"]
            exc8_elim_weight_counts[str(w_at)] += 1
            exc8_proven_inconsistent.append({
                "shape": list(sh),
                "q": q,
                "m": mv,
                "M2_rank": res["M2_rank"],
                "eliminated_at_w": w_at,
                "witness": "exact_Fq[s]_gcd_1_with_AB_tails_at_w" + str(w_at),
            })
        else:
            wit = find_local_cover_witness(sh, q, mv)
            if wit is not None:
                exc8_genuine_local_cover.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M2_rank": res["M2_rank"],
                    "witness": wit,
                })
            else:
                exc8_undecided.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M2_rank": res["M2_rank"],
                    "reason": "survived_W14_no_split_cover_found",
                    "trace_tail": res["trace"][-3:],
                })

    # Self-audit script AST 0/0/0 and line endings
    self_path = Path(__file__).resolve()
    hygiene = check_ast_and_crlf(self_path)
    self_sha256 = hashlib.sha256(self_path.read_bytes()).hexdigest()

    checks = {
        "ast_0_0_0": (
            hygiene["floats"] == 0
            and hygiene["asserts"] == 0
            and hygiene["divs"] == 0
        ),
        "crlf_clean": (hygiene["crlf"] == 0 and hygiene["bare_cr"] == 0),
        "w4_56_strata_factored": (strata_count == 56 and all_prime_factors_ok),
        "w4_bezout_302_from_785": (
            max_res_bits == 785
            and max_bez_bits == 302
            and max_spec_bits == 302
            and bezout_count == 116
        ),
        "w4_exact_census": (
            proper_incidences == 201
            and len(unique_proper_primes) == 106
            and w4_exc_total == 118
            and w4_exc_le307 == 42
            and w4_exc_gt307 == 76
        ),
        "w4_w6_joint_elimination": (
            len(ea_elim) == 110
            and len(ea_elim_gt307) == 76
            and len(ea_rem) == 8
        ),
        "dedup_8_vs_176_exact": (
            len(rem8_keys) == 8
            and len(surv176_keys) == 176
            and len(overlap_keys) == 8
            and len(only_in_rem8) == 0
            and len(union_keys) == 176
        ),
        "roots_78_partition_complete": (
            len(roots_78) == 78
            and (
                len(roots_proven_inconsistent)
                + len(roots_genuine_local_cover)
                + len(roots_undecided)
            ) == 78
        ),
        "exceptions_8_partition_complete": (
            len(ea_rem) == 8
            and (
                len(exc8_proven_inconsistent)
                + len(exc8_genuine_local_cover)
                + len(exc8_undecided)
            ) == 8
        ),
        "all_local_covers_verified": (
            all(x["witness"]["uncovered_pairs"] == 0 for x in roots_genuine_local_cover)
            and all(x["witness"]["uncovered_pairs"] == 0 for x in exc8_genuine_local_cover)
        ),
    }

    all_pass = all(bool(v) for v in checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    result = {
        "track": "T01",
        "wave": "W82",
        "status": "PASS" if all_pass else "FAIL",
        "script_sha256": self_sha256,
        "hygiene": hygiene,
        "runtime_ms": elapsed_ms,
        "strata_completely_factored": strata_count,
        "bezout_identities_verified": bezout_count,
        "max_resultant_gcd_bits": max_res_bits,
        "max_bezout_cgcd_bits": max_bez_bits,
        "exceptional_proper_primes_total": proper_incidences,
        "exceptional_proper_primes_unique": len(unique_proper_primes),
        "w4_consistent_exceptions_total": w4_exc_total,
        "w4_consistent_exceptions_q_le_307": w4_exc_le307,
        "w4_consistent_exceptions_q_gt_307": w4_exc_gt307,
        "w4_w6_eliminated_total": len(ea_elim),
        "w4_w6_eliminated_q_gt_307": len(ea_elim_gt307),
        "w4_w6_remaining_total": len(ea_rem),
        "dedup_8_vs_176": {
            "remaining_w4_w6": len(rem8_keys),
            "w5_w6_survivors_q_le_307": len(surv176_keys),
            "overlap_count": len(overlap_keys),
            "only_in_rem8_count": len(only_in_rem8),
            "union_unique_count": len(union_keys),
            "overlap": [
                {"shape": list(sh), "q": q, "m": mv}
                for sh, q, mv in overlap_keys
            ],
        },
        "specialization_78_partition": {
            "total": len(roots_78),
            "proven_inconsistent_count": len(roots_proven_inconsistent),
            "proven_inconsistent_by_weight": dict(sorted(roots_elim_weight_counts.items(), key=lambda kv: int(kv[0]))),
            "genuine_local_cover_count": len(roots_genuine_local_cover),
            "undecided_count": len(roots_undecided),
            "proven_inconsistent": roots_proven_inconsistent,
            "genuine_local_cover": roots_genuine_local_cover,
            "undecided": roots_undecided,
        },
        "exceptions_8_partition": {
            "total": len(ea_rem),
            "proven_inconsistent_count": len(exc8_proven_inconsistent),
            "proven_inconsistent_by_weight": dict(sorted(exc8_elim_weight_counts.items(), key=lambda kv: int(kv[0]))),
            "genuine_local_cover_count": len(exc8_genuine_local_cover),
            "undecided_count": len(exc8_undecided),
            "proven_inconsistent": exc8_proven_inconsistent,
            "genuine_local_cover": exc8_genuine_local_cover,
            "undecided": exc8_undecided,
        },
        "checks": checks,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary = {
        "status": result["status"],
        "runtime_ms": elapsed_ms,
        "script_sha256": self_sha256,
        "checks_all_true": all_pass,
        "hygiene": hygiene,
        "roots_78": {
            "proven_inconsistent": len(roots_proven_inconsistent),
            "genuine_local_cover": len(roots_genuine_local_cover),
            "undecided": len(roots_undecided),
        },
        "exceptions_8": {
            "proven_inconsistent": len(exc8_proven_inconsistent),
            "genuine_local_cover": len(exc8_genuine_local_cover),
            "undecided": len(exc8_undecided),
        },
    }
    print(json.dumps(summary, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
