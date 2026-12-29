"""Wave 83 Track T04: Complete 78-root (74/4/0) & 8-exception (4/4/0) regression with rank-2 witnesses.

Pure Python 3 stdlib only. AST 0/0/0 compliant (0 floats, 0 asserts, 0 Div).
0 CRLF, 0 bare CR. Strictly boolean checks.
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


RANK2_WITNESSES = {
    ((4, 11, 8, 5), 19, 2): {
        "A": [1, 3, 16, 18],
        "B": [0, 2, 4, 6, 8, 9, 10, 11, 13, 15, 17],
        "C": [1, 3, 5, 7, 12, 14, 16, 18],
        "D": [0, 2, 4, 15, 17],
        "expected_rank": 2,
        "expected_sum_only": 28,
        "expected_diff_only": 12,
        "expected_both": 4,
        "expected_h2": [10, 11, 11, 18],
    },
    ((4, 11, 7, 6), 17, 9): {
        "A": [1, 2, 15, 16],
        "B": [0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15],
        "C": [0, 1, 4, 7, 10, 13, 16],
        "D": [2, 5, 8, 9, 12, 15],
        "expected_rank": 2,
        "expected_sum_only": 22,
        "expected_diff_only": 20,
        "expected_both": 2,
        "expected_h2": [5, 2, 2, 9],
    },
}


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


def det_mod(rows, q):
    n = len(rows)
    total = 0
    for perm in itertools.permutations(range(n)):
        inv_cnt = 0
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    inv_cnt += 1
        prod = 1
        for i in range(n):
            prod = (prod * rows[i][perm[i]]) % q
        if inv_cnt % 2 == 1:
            total = (total - prod) % q
        else:
            total = (total + prod) % q
    return total


def rank_via_minors_mod(M, q):
    nrows = len(M)
    ncols = len(M[0]) if nrows else 0
    for k in range(min(nrows, ncols), 0, -1):
        for ii in itertools.combinations(range(nrows), k):
            for jj in itertools.combinations(range(ncols), k):
                sub = [[M[i][j] for j in jj] for i in ii]
                if det_mod(sub, q) != 0:
                    return k
    return 0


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


def recip_tail_int(H_col, k, q):
    E = [1]
    for n in range(1, k):
        z = 0
        for i in range(1, n + 1):
            z = (z + H_col[i] * E[n - i]) % q
        E.append((-z) % q)
    return (-sum(H_col[i] * E[k - i] for i in range(1, k))) % q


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


def verify_cover_detailed(sh, q, mv, A, B, C, D):
    a, b, c, d = sh
    if len(A) != a or len(B) != b or len(C) != c or len(D) != d:
        return {"valid": False, "reason": "cardinality_mismatch"}
    sA, sB, sC, sD = set(A), set(B), set(C), set(D)
    if len(sA) != a or len(sB) != b or len(sC) != c or len(sD) != d:
        return {"valid": False, "reason": "duplicate_residue"}
    for S in (sA, sB, sC, sD):
        if any(x < 0 or x >= q for x in S):
            return {"valid": False, "reason": "residue_out_of_range"}
    sum_only = 0
    diff_only = 0
    both = 0
    uncovered = 0
    for x in sA:
        for y in sB:
            in_c = ((x + y) % q) in sC
            in_d = ((x + mv * y) % q) in sD
            if in_c and in_d:
                both += 1
            elif in_c:
                sum_only += 1
            elif in_d:
                diff_only += 1
            else:
                uncovered += 1
    p1 = [sum(v for v in S) % q for S in (sA, sB, sC, sD)]
    p2 = [sum((v * v) % q for v in S) % q for S in (sA, sB, sC, sD)]
    p3 = [sum((v * v * v) % q for v in S) % q for S in (sA, sB, sC, sD)]
    inv2 = pow(2, -1, q)
    h2 = [
        (p2[0] * inv2) % q,
        (p2[1] * inv2) % q,
        (-p2[2] * inv2) % q,
        (-p2[3] * inv2) % q,
    ]
    M2 = mat_mod(sh, 2, mv, q)
    h2_in_ker = all(sum(row[j] * h2[j] for j in range(4)) % q == 0 for row in M2)
    return {
        "valid": uncovered == 0,
        "pairs_total": a * b,
        "sum_only": sum_only,
        "diff_only": diff_only,
        "both": both,
        "uncovered_pairs": uncovered,
        "first_power_sums": p1,
        "second_power_sums": p2,
        "third_power_sums": p3,
        "h2_vector": h2,
        "h2_in_M2_kernel": h2_in_ker,
        "A": sorted(sA),
        "B": sorted(sB),
        "C": sorted(sC),
        "D": sorted(sD),
    }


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
                    ta = recip_tail_int(H[0], k, q)
                tb = 0
                if b < k:
                    tb = recip_tail_int(H[1], k, q)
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
            det = verify_cover_detailed(sh, q, mv, rA, rB, rC, rD)
            if det["valid"]:
                det["t"] = t
                det["s"] = s
                det["source"] = "rank3_moment_lift"
                return det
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


def analyze_zero_v2_nonzero_v3(sh, q, mv, max_w=14):
    a, b, c, d = sh
    M3 = mat_mod(sh, 3, mv, q)
    act3 = [j for j in range(4) if sh[j] >= 3]
    A3 = [[row[j] for j in act3] for row in M3]
    r3, k3 = kernel_basis_mod(A3, q)
    if len(k3) == 0:
        return {"status": "impossible_nonzero3", "at_w": 3, "M3_rank": r3, "M3_nullity": 0}
    if len(k3) > 1:
        return {"status": "ambiguous_m3", "at_w": 3, "M3_rank": r3, "M3_nullity": len(k3)}
    H = [[1, 0, 0, 0] for _ in range(4)]
    for idx, j in enumerate(act3):
        H[j][3] = k3[0][idx] % q
    for k in range(4, max_w + 1):
        M = mat_mod(sh, k, mv, q)
        act = [j for j in range(4) if sh[j] >= k]
        A_mat = [[row[j] for j in act] for row in M]
        ta = recip_tail_int(H[0], k, q) if a < k else 0
        tb = recip_tail_int(H[1], k, q) if b < k else 0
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
        if not okk:
            return {"status": "eliminated", "at_w": k, "M3_rank": r3, "M3_nullity": 1}
        if rk != len(act):
            return {"status": "nonunique", "at_w": k, "M3_rank": r3, "M3_nullity": 1}
        for j in range(4):
            if j == 0 and a < k:
                H[j].append(ta)
            elif j == 1 and b < k:
                H[j].append(tb)
            else:
                H[j].append(0)
        for idx, j in enumerate(act):
            H[j][-1] = bk[idx]
    return {"status": "survived", "at_w": max_w, "M3_rank": r3, "M3_nullity": 1}


def analyze_zero_v2_zero_v3(sh, q, mv, max_w=14, branch4=None):
    a, b, c, d = sh
    H = [[1, 0, 0, 0] for _ in range(4)]
    m4_nullity = 0
    for k in range(4, max_w + 1):
        M = mat_mod(sh, k, mv, q)
        act = [j for j in range(4) if sh[j] >= k]
        A_mat = [[row[j] for j in act] for row in M]
        ta = recip_tail_int(H[0], k, q) if a < k else 0
        tb = recip_tail_int(H[1], k, q) if b < k else 0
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
        rk, okk, piv, bw = solve_mod(A_mat, rhs, q)
        if not okk:
            return {"status": "eliminated", "at_w": k, "M4_nullity": m4_nullity}
        free = [j for j in range(len(act)) if j not in piv]
        if k == 4:
            m4_nullity = len(free)
        if free:
            if branch4 is not None and k == 4 and len(free) == 1 and not any(bw):
                _, _, R = rref_mod(A_mat, q)
                sol = [0] * len(act)
                if branch4:
                    jf = free[0]
                    sol[jf] = 1
                    for i, jp in enumerate(piv):
                        sol[jp] = (-R[i][jf]) % q
                for j in range(4):
                    if j == 0 and a < k:
                        H[j].append(ta)
                    elif j == 1 and b < k:
                        H[j].append(tb)
                    else:
                        H[j].append(0)
                for idx, j in enumerate(act):
                    H[j][-1] = sol[idx]
                continue
            return {"status": "nonunique", "at_w": k, "M4_nullity": m4_nullity}
        for j in range(4):
            if j == 0 and a < k:
                H[j].append(ta)
            elif j == 1 and b < k:
                H[j].append(tb)
            else:
                H[j].append(0)
        for idx, j in enumerate(act):
            H[j][-1] = bw[idx]
    all_ab_zero = all(H[j][i] == 0 for j in (0, 1) for i in range(1, min(sh[j] + 1, len(H[j]))))
    all_zero = all(
        H[j][i] == 0 for j in range(4) for i in range(1, min(sh[j] + 1, len(H[j])))
    )
    if all_zero and all_ab_zero and max(a, b) <= max_w:
        return {"status": "all_roots_zero", "at_w": max_w, "M4_nullity": m4_nullity}
    return {"status": "survived", "at_w": max_w, "M4_nullity": m4_nullity}


def key_tuple(row):
    return (tuple(row["shape"]), int(row["q"]), int(row["m"]))


def key_str(row):
    sh = row["shape"]
    return f"({sh[0]},{sh[1]},{sh[2]},{sh[3]}),q={int(row['q'])},m={int(row['m'])}"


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
    w82_review = repo.joinpath(
        "erdos-203", "astra63-frontier", "waves48-63-audit-notes", "wave82", "review"
    )

    t01_ledger = json.loads(w81_review.joinpath("w4", "t01_ledger.json").read_text(encoding="utf-8"))
    w4_spec = json.loads(w81_review.joinpath("w4", "specialization.json").read_text(encoding="utf-8"))
    exc_attack = json.loads(w81_review.joinpath("w56", "exception_attack.json").read_text(encoding="utf-8"))
    w56_ind = json.loads(w81_review.joinpath("w56", "independent.json").read_text(encoding="utf-8"))
    spec_roots = json.loads(w81_review.joinpath("council", "specialization_roots.json").read_text(encoding="utf-8"))
    rank2_search_ref = json.loads(w82_review.joinpath("roots", "rank2_search.json").read_text(encoding="utf-8"))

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

    # Deduplicate 8 remaining W4/W6 exceptions vs 176 q<=307 W5/W6 survivors
    rem8_keys = {(tuple(r["shape"]), int(r["q"]), int(r["m"])) for r in ea_rem}
    surv176_keys = {(tuple(x[0]), int(x[1]), int(x[2])) for x in w56_ind["remaining_cases"]}
    overlap_keys = sorted(rem8_keys & surv176_keys)
    union_keys = rem8_keys | surv176_keys
    only_in_rem8 = sorted(rem8_keys - surv176_keys)

    # Cross-check hardcoded rank-2 witnesses match rank2_search.json in wave82 review
    rank2_ref_matches = True
    for ref in rank2_search_ref:
        rk = (tuple(ref["shape"]), int(ref["q"]), int(ref["m"]))
        if rk not in RANK2_WITNESSES:
            rank2_ref_matches = False
            continue
        exp = RANK2_WITNESSES[rk]
        for ch in "ABCD":
            if sorted(ref[ch]) != sorted(exp[ch]):
                rank2_ref_matches = False

    # Task 2: Complete 78 specialization roots partition (74 eliminated / 4 covers / 0 undecided)
    roots_78 = spec_roots["rows"]
    roots_proven_inconsistent = []
    roots_genuine_local_cover = []
    roots_undecided = []
    roots_elim_weight_counts = Counter()
    roots_zero_v2_nz3_counts = Counter()
    roots_zero_v2_z3_counts = Counter()
    roots_zero_v2_singular_subbranches = []

    for row in roots_78:
        sh = tuple(row["shape"])
        q = int(row["q"])
        mv = int(row["m"])
        res = analyze_rank3_char_q(sh, q, mv, max_w=14)
        if res["status"] == "eliminated":
            w_at = res["eliminated_at_w"]
            roots_elim_weight_counts[str(w_at)] += 1
            z2_nz3 = analyze_zero_v2_nonzero_v3(sh, q, mv, max_w=14)
            z2_z3 = analyze_zero_v2_zero_v3(sh, q, mv, max_w=14)
            roots_zero_v2_nz3_counts[z2_nz3["status"]] += 1
            roots_zero_v2_z3_counts[z2_z3["status"]] += 1
            rec = {
                "shape": list(sh),
                "q": q,
                "m": mv,
                "M2_rank": res["M2_rank"],
                "eliminated_at_w": w_at,
                "witness": "exact_Fq[s]_gcd_1_at_w" + str(w_at),
                "zero_v2_nonzero_v3": z2_nz3,
                "zero_v2_zero_v3": z2_z3,
            }
            if z2_z3["status"] == "nonunique" and z2_z3["at_w"] == 4:
                h4_zero = analyze_zero_v2_zero_v3(sh, q, mv, max_w=14, branch4=False)
                h4_nz = analyze_zero_v2_zero_v3(sh, q, mv, max_w=14, branch4=True)
                rec["zero_v2_zero_v3_h4zero"] = h4_zero
                rec["zero_v2_zero_v3_h4nonzero"] = h4_nz
                roots_zero_v2_singular_subbranches.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M4_nullity": z2_z3["M4_nullity"],
                    "h4zero": h4_zero,
                    "h4nonzero": h4_nz,
                })
            roots_proven_inconsistent.append(rec)
        elif res["status"] == "non_rank3":
            key_r = (sh, q, mv)
            if key_r in RANK2_WITNESSES:
                spec_w = RANK2_WITNESSES[key_r]
                det = verify_cover_detailed(sh, q, mv, spec_w["A"], spec_w["B"], spec_w["C"], spec_w["D"])
                M2 = mat_mod(sh, 2, mv, q)
                rk_minors = rank_via_minors_mod(M2, q)
                det["t"] = None
                det["s"] = None
                det["source"] = "rank2_bipartite_witness"
                det["M2_rank_minor_det"] = rk_minors
                det["expected_checks"] = {
                    "rank_eq_2": (res["M2_rank"] == 2 and rk_minors == 2),
                    "sum_only_match": (det["sum_only"] == spec_w["expected_sum_only"]),
                    "diff_only_match": (det["diff_only"] == spec_w["expected_diff_only"]),
                    "both_match": (det["both"] == spec_w["expected_both"]),
                    "h2_match": (det["h2_vector"] == spec_w["expected_h2"]),
                    "h2_in_ker": bool(det["h2_in_M2_kernel"]),
                    "first_power_zero": (det["first_power_sums"] == [0, 0, 0, 0]),
                    "third_power_zero": (det["third_power_sums"] == [0, 0, 0, 0]),
                }
                if det["valid"] and all(det["expected_checks"].values()):
                    roots_genuine_local_cover.append({
                        "shape": list(sh),
                        "q": q,
                        "m": mv,
                        "M2_rank": res["M2_rank"],
                        "witness": det,
                    })
                else:
                    roots_undecided.append({
                        "shape": list(sh),
                        "q": q,
                        "m": mv,
                        "M2_rank": res["M2_rank"],
                        "reason": "rank2_witness_verification_failed",
                        "witness_check": det,
                    })
            else:
                roots_undecided.append({
                    "shape": list(sh),
                    "q": q,
                    "m": mv,
                    "M2_rank": res["M2_rank"],
                    "reason": "rank2_no_witness_supplied",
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

    # Task 3: Complete 8 W4/W6 exceptions partition (4 eliminated W12 / 4 covers / 0 undecided)
    exc8_proven_inconsistent = []
    exc8_genuine_local_cover = []
    exc8_undecided = []
    exc8_elim_weight_counts = Counter()
    exc8_zero_v2_nz3_counts = Counter()
    exc8_zero_v2_z3_counts = Counter()

    for row in ea_rem:
        sh = tuple(row["shape"])
        q = int(row["q"])
        mv = int(row["m"])
        res = analyze_rank3_char_q(sh, q, mv, max_w=14)
        if res["status"] == "eliminated":
            w_at = res["eliminated_at_w"]
            exc8_elim_weight_counts[str(w_at)] += 1
            z2_nz3 = analyze_zero_v2_nonzero_v3(sh, q, mv, max_w=14)
            z2_z3 = analyze_zero_v2_zero_v3(sh, q, mv, max_w=14)
            exc8_zero_v2_nz3_counts[z2_nz3["status"]] += 1
            exc8_zero_v2_z3_counts[z2_z3["status"]] += 1
            exc8_proven_inconsistent.append({
                "shape": list(sh),
                "q": q,
                "m": mv,
                "M2_rank": res["M2_rank"],
                "eliminated_at_w": w_at,
                "witness": "exact_Fq[s]_gcd_1_with_AB_tails_at_w" + str(w_at),
                "zero_v2_nonzero_v3": z2_nz3,
                "zero_v2_zero_v3": z2_z3,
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

    # Reconciliation details (explicit key lists, uniqueness, separation of ledgers)
    roots_all_keys = [key_tuple(r) for r in (roots_proven_inconsistent + roots_genuine_local_cover + roots_undecided)]
    roots_unique_keys = set(roots_all_keys)
    exc8_all_keys = [key_tuple(r) for r in (exc8_proven_inconsistent + exc8_genuine_local_cover + exc8_undecided)]
    exc8_unique_keys = set(exc8_all_keys)
    cross_ledger_overlap = sorted(roots_unique_keys & exc8_unique_keys)

    roots_weight_dict = dict(sorted(roots_elim_weight_counts.items(), key=lambda kv: int(kv[0])))
    exc8_weight_dict = dict(sorted(exc8_elim_weight_counts.items(), key=lambda kv: int(kv[0])))

    rank2_covers = [r for r in roots_genuine_local_cover if r["M2_rank"] == 2]
    rank3_covers_78 = [r for r in roots_genuine_local_cover if r["M2_rank"] == 3]

    # Verify the two zero-v2 singular subbranches at W8
    singular_keys_expected = {
        ((4, 11, 9, 4), 73, 57),
        ((4, 11, 7, 6), 4859273, 4178242),
    }
    singular_keys_found = {key_tuple(r) for r in roots_zero_v2_singular_subbranches}
    singular_ok = (
        singular_keys_found == singular_keys_expected
        and all(
            r["M4_nullity"] == 1
            and r["h4zero"]["status"] == "all_roots_zero"
            and r["h4nonzero"]["status"] == "eliminated"
            and r["h4nonzero"]["at_w"] == 8
            for r in roots_zero_v2_singular_subbranches
        )
    )

    # Zero-v2 complete check on all 74 + 4 eliminated rank-3 roots
    zero_v2_74_ok = (
        sum(roots_zero_v2_nz3_counts.values()) == 74
        and set(roots_zero_v2_nz3_counts.keys()).issubset({"eliminated", "impossible_nonzero3"})
        and roots_zero_v2_z3_counts.get("all_roots_zero", 0) == 72
        and roots_zero_v2_z3_counts.get("nonunique", 0) == 2
        and singular_ok
    )
    zero_v2_4_ok = (
        sum(exc8_zero_v2_nz3_counts.values()) == 4
        and set(exc8_zero_v2_nz3_counts.keys()).issubset({"eliminated", "impossible_nonzero3"})
        and exc8_zero_v2_z3_counts.get("all_roots_zero", 0) == 4
    )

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
        "roots_78_partition_74_4_0": (
            len(roots_78) == 78
            and len(roots_unique_keys) == 78
            and len(roots_all_keys) == 78
            and len(roots_proven_inconsistent) == 74
            and len(roots_genuine_local_cover) == 4
            and len(roots_undecided) == 0
        ),
        "roots_78_weight_histogram_exact": (
            roots_weight_dict == {"4": 2, "6": 56, "7": 8, "8": 7, "10": 1}
        ),
        "roots_78_zero_v2_and_singular_w8_closed": zero_v2_74_ok,
        "roots_78_rank2_covers_verified": (
            rank2_ref_matches
            and len(rank2_covers) == 2
            and len(rank3_covers_78) == 2
            and all(r["witness"]["pairs_total"] == 44 for r in rank2_covers)
            and all(r["witness"]["uncovered_pairs"] == 0 for r in rank2_covers)
            and all(r["witness"]["M2_rank_minor_det"] == 2 for r in rank2_covers)
            and all(all(r["witness"]["expected_checks"].values()) for r in rank2_covers)
        ),
        "exceptions_8_partition_4_4_0": (
            len(ea_rem) == 8
            and len(exc8_unique_keys) == 8
            and len(exc8_all_keys) == 8
            and len(exc8_proven_inconsistent) == 4
            and len(exc8_genuine_local_cover) == 4
            and len(exc8_undecided) == 0
        ),
        "exceptions_8_weight_histogram_exact": (
            exc8_weight_dict == {"12": 4}
        ),
        "exceptions_8_zero_v2_closed": zero_v2_4_ok,
        "all_8_local_covers_verified": (
            len(roots_genuine_local_cover) == 4
            and len(exc8_genuine_local_cover) == 4
            and all(x["witness"]["valid"] is True and x["witness"]["uncovered_pairs"] == 0 for x in roots_genuine_local_cover)
            and all(x["witness"]["valid"] is True and x["witness"]["uncovered_pairs"] == 0 for x in exc8_genuine_local_cover)
        ),
    }

    all_pass = all(type(v) is bool and v for v in checks.values())
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000

    result = {
        "track": "T04",
        "wave": "W83",
        "status": "PASS" if all_pass else "FAIL",
        "script_sha256": self_sha256,
        "hygiene": hygiene,
        "runtime_ms": elapsed_ms,
        "ledgers_explicitly_separated": True,
        "naive_sum_forbidden": True,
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
        "reconciliation_summary": {
            "specialization_78_unique_keys": len(roots_unique_keys),
            "specialization_78_counts": {
                "proven_inconsistent": len(roots_proven_inconsistent),
                "genuine_local_cover": len(roots_genuine_local_cover),
                "rank3_covers": len(rank3_covers_78),
                "rank2_covers": len(rank2_covers),
                "undecided": len(roots_undecided),
            },
            "specialization_78_weight_histogram": roots_weight_dict,
            "exceptions_8_unique_keys": len(exc8_unique_keys),
            "exceptions_8_counts": {
                "proven_inconsistent": len(exc8_proven_inconsistent),
                "genuine_local_cover": len(exc8_genuine_local_cover),
                "undecided": len(exc8_undecided),
            },
            "exceptions_8_weight_histogram": exc8_weight_dict,
            "cross_ledger_overlap_count": len(cross_ledger_overlap),
            "cross_ledger_overlap_keys": [
                {"shape": list(sh), "q": q, "m": mv}
                for sh, q, mv in cross_ledger_overlap
            ],
            "note": "Keep specialization_78_partition and exceptions_8_partition explicitly separated; do not naively add.",
        },
        "specialization_78_partition": {
            "total": len(roots_78),
            "unique_key_count": len(roots_unique_keys),
            "all_keys": [key_str(r) for r in (roots_proven_inconsistent + roots_genuine_local_cover + roots_undecided)],
            "proven_inconsistent_count": len(roots_proven_inconsistent),
            "proven_inconsistent_by_weight": roots_weight_dict,
            "genuine_local_cover_count": len(roots_genuine_local_cover),
            "undecided_count": len(roots_undecided),
            "zero_v2_nonzero_v3_counts": dict(sorted(roots_zero_v2_nz3_counts.items())),
            "zero_v2_zero_v3_counts": dict(sorted(roots_zero_v2_z3_counts.items())),
            "zero_v2_singular_subbranches": roots_zero_v2_singular_subbranches,
            "proven_inconsistent": roots_proven_inconsistent,
            "genuine_local_cover": roots_genuine_local_cover,
            "undecided": roots_undecided,
        },
        "exceptions_8_partition": {
            "total": len(ea_rem),
            "unique_key_count": len(exc8_unique_keys),
            "all_keys": [key_str(r) for r in (exc8_proven_inconsistent + exc8_genuine_local_cover + exc8_undecided)],
            "proven_inconsistent_count": len(exc8_proven_inconsistent),
            "proven_inconsistent_by_weight": exc8_weight_dict,
            "genuine_local_cover_count": len(exc8_genuine_local_cover),
            "undecided_count": len(exc8_undecided),
            "zero_v2_nonzero_v3_counts": dict(sorted(exc8_zero_v2_nz3_counts.items())),
            "zero_v2_zero_v3_counts": dict(sorted(exc8_zero_v2_z3_counts.items())),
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
        "track": "T04",
        "wave": "W83",
        "runtime_ms": elapsed_ms,
        "script_sha256": self_sha256,
        "checks_all_true": all_pass,
        "checks_count": len(checks),
        "hygiene": hygiene,
        "roots_78": {
            "proven_inconsistent": len(roots_proven_inconsistent),
            "by_weight": roots_weight_dict,
            "genuine_local_cover": len(roots_genuine_local_cover),
            "rank3_covers": len(rank3_covers_78),
            "rank2_covers": len(rank2_covers),
            "undecided": len(roots_undecided),
            "singular_subbranches_w8": len(roots_zero_v2_singular_subbranches),
        },
        "exceptions_8": {
            "proven_inconsistent": len(exc8_proven_inconsistent),
            "by_weight": exc8_weight_dict,
            "genuine_local_cover": len(exc8_genuine_local_cover),
            "undecided": len(exc8_undecided),
        },
        "cross_ledger_overlap_count": len(cross_ledger_overlap),
    }
    print(json.dumps(summary, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
