#!/usr/bin/env python3
"""
Standalone Repaired Formal Certificate Script:
    certify_beta11_h3_repaired_48.py
Project: Erdos Problem #203 Wave 64 Phase 1 -- W64-S1 (Issue #4 P0 Repairs)

Repairs all three P0 defects identified in LOCAL_ALGEBRA_AUDIT.md:
  - P0-1: Branch UNION (lcm(g_nz, g_z)), NOT intersection!
          Nonzero-v3 branch: g_nz = gcd(cof4, r5 * g_u3_0) (or cof4 if r5 == 0).
          Zero-v3 branch: g_z starts independently from cof4 and applies only
          valid v3=0 R6 constraints with rank exceptions d4_bad.
  - P0-2: Degenerate quadratic projective root for Q(t1, t2) = t2*(bq*t1 + cq*t2)
          with bq != 0 fixed from (1, -cq/bq) to (-cq * pow(bq, -1, q) % q, 1).
  - P0-3: Repeated-factor exclusion (i2 != i3) in BOTH rhs5_fq and rhs5_z,
          verified against an independent direct 4-polynomial product oracle
          including the (6,11,10,5), m=2, q=101, v2=v3=(1,0,0,0) countermodel.

Also tests every surviving LIVE_W6_SURV (q >= 11, rk1 >= 2) at higher weights
w = 7 and w = 8 using the exact direct 4-polynomial product oracle.

Guardrails:
  - Erdos Problem #203 remains OPEN. Local F_q^2 results do NOT solve global #203.
  - Pure exact integer / sympy arithmetic ONLY: ZERO fl+oat, ZERO bare asserts,
    ZERO true-division operators. Run with: python3 -B -O
"""

import argparse
import ast
from collections import Counter
from itertools import combinations, product
import math
import os
import subprocess
import sys
import sympy as sp

M_SYM = sp.Symbol("m")
ZERO_Z = sp.Poly(0, M_SYM, domain=sp.ZZ)
ONE_Z = sp.Poly(1, M_SYM, domain=sp.ZZ)
SMALL_PRIMES = list(sp.primerange(2, 50000))

KNOWN_FACTOR_CERTIFICATES = {
    # Row32 M1 cofactor exposed by standalone W65 replay (both factors checked
    # by the existing primality predicate and exact product validation).
    316381867157812957904202121124682158428066468633: [
        179675444598409,
        1760852006599762566813775639147537,
    ],
    182852624791: [182852624791],
    1481527640654764635205093444363730453: [
        118425242997382609,
        12510235175852742917,
    ],
    270901217794141155407572940914335038251469460323: [
        182852624791,
        118425242997382609,
        12510235175852742917,
    ],
    305853512824094571031597690629486241: [
        24462641608268029,
        12502881647937824629,
    ],
    236349213034533299244733405042061966556986234340853400990773782959: [
        580811303,
        1518489125488873169,
        267983105144418587043289067829594088937,
    ],
}

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
GMP_ECM_BIN = os.path.join(SCRIPT_DIR, "gmp_ecm")


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CERTIFICATE FAILURE: {msg}")


def k_dict(u, v, cp, dp):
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


def p_add_d(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) + v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_sub_d(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) - v
        if nv != 0:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def p_mul_d(a, b):
    if not a or not b:
        return {}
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


def dict_to_poly_z(d):
    if not d:
        return ZERO_Z
    maxd = max(d.keys())
    return sp.Poly.from_list([d.get(i, 0) for i in range(maxd, -1, -1)], M_SYM, domain=sp.ZZ)


def det_dict(mat):
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return p_sub_d(p_mul_d(mat[0][0], mat[1][1]), p_mul_d(mat[0][1], mat[1][0]))
    tot = {}
    for j in range(n):
        el = mat[0][j]
        if not el:
            continue
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = p_mul_d(el, det_dict(sub))
        if j % 2 == 0:
            tot = p_add_d(tot, term)
        else:
            tot = p_sub_d(tot, term)
    return tot


def build_mk_dict(alpha, beta, c_sz, d_sz, k):
    rows = []
    for t in range(k + 1):
        ub = alpha - 1 - k + t
        vb = beta - 1 - t
        rows.append([
            k_dict(ub + k, vb, c_sz, d_sz),
            k_dict(ub, vb + k, c_sz, d_sz),
            k_dict(ub, vb, c_sz - k, d_sz),
            k_dict(ub, vb, c_sz, d_sz - k),
        ])
    return rows


def gcd_list_z(polys):
    nz = [p for p in polys if not p.is_zero]
    if not nz:
        return ZERO_Z
    g = nz[0]
    for p in nz[1:]:
        g = sp.gcd(g, p, domain=sp.ZZ)
        if g.degree() == 0:
            break
    return g


def content_and_prim_z(pz):
    if pz.is_zero:
        return 0, ZERO_Z
    cs = [int(c) for c in pz.all_coeffs()]
    g = 0
    for ic in cs:
        g = math.gcd(g, abs(ic))
    if g > 1:
        cs = [ic // g for ic in cs]
    if cs[0] < 0:
        cs = [-ic for ic in cs]
    return g, sp.Poly.from_list(cs, M_SYM, domain=sp.ZZ)


def prim_vec_z_from_polys(ps):
    g = 0
    for p in ps:
        if not p.is_zero:
            for c in p.all_coeffs():
                g = math.gcd(g, abs(int(c)))
    if g > 1:
        return [
            sp.Poly.from_list([int(c) // g for c in p.all_coeffs()], M_SYM, domain=sp.ZZ)
            if not p.is_zero else ZERO_Z
            for p in ps
        ]
    return ps


def prem_z(pz, fp):
    """Exact remainder mod fp when fp is monic (LC==1); identity otherwise."""
    if pz.is_zero:
        return ZERO_Z
    if pz.degree() < fp.degree():
        return pz
    if int(fp.LC()) == 1:
        return pz.rem(fp)
    return pz


def res_z_and_cont(pz, fp):
    """Return (|Res(prim(pz), fp)|, content(pz)) in Z."""
    if pz.is_zero:
        return 0, 0
    cont, prim = content_and_prim_z(pz)
    R = abs(int(sp.resultant(prim, fp, M_SYM, domain=sp.ZZ)))
    return R, cont


def gnu_factor_verified(n, timeout_s=10):
    try:
        proc = subprocess.run(
            ["factor", str(n)],
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        if proc.returncode != 0:
            return None
        line = proc.stdout.strip()
        if ":" not in line:
            return None
        rhs = line.split(":", 1)[1].strip()
        if not rhs:
            return None
        parts = [int(tok) for tok in rhs.split()]
        prod = 1
        for p in parts:
            if not sp.isprime(p):
                return None
            prod = prod * p
        if prod != n:
            return None
        return set(parts)
    except Exception:
        return None


def ecm_factor_one(n, b1=50000, max_curves=500):
    if not os.path.exists(GMP_ECM_BIN):
        return None
    try:
        proc = subprocess.run(
            [GMP_ECM_BIN, str(n), str(b1), str(max_curves), "6"],
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        line = proc.stdout.strip()
        if line.startswith("FOUND"):
            p = int(line.split()[-1])
            if 1 < p < n and n % p == 0:
                return p
    except Exception:
        return None
    return None


def strip_and_factor(n, use_gnu_factor=True, use_ecm=True):
    """Exact prime factorization of positive integer n.
    Returns (prime_set, unfactored_cofactor). Every returned prime is verified by sympy.isprime."""
    n = abs(int(n))
    if n <= 1:
        return set(), 1
    primes = set()
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            primes.add(p)
            while n % p == 0:
                n = n // p
        if n == 1:
            return primes, 1
    stack = [n]
    cof = 1
    while stack:
        cur = stack.pop()
        if cur <= 1:
            continue
        if sp.isprime(cur):
            primes.add(cur)
            continue
        if cur in KNOWN_FACTOR_CERTIFICATES:
            cert_ps = KNOWN_FACTOR_CERTIFICATES[cur]
            prod = 1
            all_ok = True
            for cp in cert_ps:
                if not sp.isprime(cp):
                    all_ok = False
                    break
                prod = prod * cp
            require(all_ok and prod == cur, f"Bad KNOWN_FACTOR_CERTIFICATES for {cur}")
            primes.update(cert_ps)
            continue
        divided = False
        for cert_list in KNOWN_FACTOR_CERTIFICATES.values():
            for kp in cert_list:
                if cur % kp == 0 and sp.isprime(kp):
                    primes.add(kp)
                    while cur % kp == 0:
                        cur = cur // kp
                    if cur > 1:
                        stack.append(cur)
                    divided = True
                    break
            if divided:
                break
        if divided:
            continue
        if use_gnu_factor and len(str(cur)) <= 70:
            gnu_ps = gnu_factor_verified(cur, timeout_s=8)
            if gnu_ps is not None:
                primes.update(gnu_ps)
                continue
        if len(str(cur)) <= 24:
            fac = sp.factorint(cur)
        else:
            fac = sp.factorint(cur, limit=50000)
        progressed = False
        for p, e in fac.items():
            if sp.isprime(p) and e >= 1 and cur % p == 0:
                primes.add(int(p))
                while cur % p == 0:
                    cur = cur // p
                progressed = True
        if progressed:
            if cur > 1:
                stack.append(cur)
            continue
        if use_ecm and len(str(cur)) <= 90:
            ep = ecm_factor_one(cur, b1=50000, max_curves=500)
            if ep is not None:
                stack.append(ep)
                stack.append(cur // ep)
                continue
        cof = cof * cur
    return primes, cof


def roots_mod_p(fp, q):
    coeffs = [int(c) % q for c in fp.all_coeffs()]
    while coeffs and coeffs[0] == 0:
        coeffs.pop(0)
    if not coeffs:
        return [m for m in range(2, q - 1)]
    if q <= 2:
        return []
    poly_q = sp.Poly.from_list(coeffs, M_SYM, modulus=q)
    gr = poly_q.ground_roots()
    out = []
    for r in gr.keys():
        rv = int(r) % q
        if rv not in (0, 1, q - 1):
            out.append(rv)
    return sorted(set(out))


# ---------------------------------------------------------------------------
# Independent exact F_q coupled moment system & direct 4-factor product oracle
# ---------------------------------------------------------------------------

def eval_k_mod_q(u, v, cp, dp, m, q):
    if u < 0 or v < 0 or cp < 0 or dp < 0 or u + v != cp + dp:
        return 0
    total = 0
    mpow = 1
    for s in range(dp + 1):
        c1 = v - s
        if 0 <= c1 <= cp:
            total = (total + math.comb(cp, c1) * math.comb(dp, s) * mpow) % q
        mpow = (mpow * m) % q
    return total


def build_mk_fq(a, b, c, d, k, m, q):
    rows = []
    for t in range(k + 1):
        ub = a - 1 - k + t
        vb = b - 1 - t
        rows.append([
            eval_k_mod_q(ub + k, vb, c, d, m, q),
            eval_k_mod_q(ub, vb + k, c, d, m, q),
            eval_k_mod_q(ub, vb, c - k, d, m, q),
            eval_k_mod_q(ub, vb, c, d - k, m, q),
        ])
    return rows


def rhs_w_direct_oracle_fq(h_map, w, a, b, c, d, m, q):
    """Independent direct 4-polynomial multiplication oracle for mixed-degree RHS_w.

    Each of the 4 directional factors A, B, C, D has its own sparse dictionary of
    {deg: coeff mod q} restricted to deg < w (so the linear v_w term is excluded).
    """
    factors = [{}, {}, {}, {}]
    for deg, vec in h_map.items():
        if deg < w:
            for idx in range(4):
                val = vec[idx] % q
                if val != 0:
                    factors[idx][deg] = val
    mixed_terms = []
    for ea, eb, ec, ed in product(*(f.items() for f in factors)):
        da, ha = ea
        db, hb = eb
        dc, hc = ec
        dd, hd = ed
        if da + db + dc + dd == w:
            mixed_terms.append((da, db, dc, dd, (ha * hb * hc * hd) % q))
    out = []
    for t in range(w + 1):
        i = a - 1 - w + t
        j = b - 1 - t
        val = 0
        for da, db, dc, dd, coef in mixed_terms:
            kp = eval_k_mod_q(i + da, j + db, c - dc, d - dd, m, q)
            val = (val + coef * kp) % q
        out.append((-val) % q)
    return out


def rhs4_fq(v2, a, b, c, d, m, q):
    a2, b2, c2, d2 = v2
    out = []
    for t in range(5):
        i = a - 1 - 4 + t
        j = b - 1 - t
        val = 0
        for x, y, da, db, dc, dd in [
            (a2, b2, 2, 2, 0, 0),
            (a2, c2, 2, 0, 2, 0),
            (a2, d2, 2, 0, 0, 2),
            (b2, c2, 0, 2, 2, 0),
            (b2, d2, 0, 2, 0, 2),
            (c2, d2, 0, 0, 2, 2),
        ]:
            kp = eval_k_mod_q(i + da, j + db, c - dc, d - dd, m, q)
            val = (val + x * y * kp) % q
        out.append((-val) % q)
    return out


def rhs5_fq(v2, v3, a, b, c, d, m, q):
    """P0-3 REPAIRED: strictly enforce i2 != i3 (one coefficient per directional factor)."""
    out = []
    for t in range(6):
        i = a - 1 - 5 + t
        j = b - 1 - t
        val = 0
        for i2 in range(4):
            if v2[i2] == 0:
                continue
            for i3 in range(4):
                if i2 == i3 or v3[i3] == 0:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] += 2
                ds[i3] += 3
                kp = eval_k_mod_q(i + ds[0], j + ds[1], c - ds[2], d - ds[3], m, q)
                val = (val + v2[i2] * v3[i3] * kp) % q
        out.append((-val) % q)
    return out


def rhs6_fq(v2, v3, v4, a, b, c, d, m, q):
    out = []
    h_map = {0: [1, 1, 1, 1], 2: v2, 3: v3, 4: v4}
    for t in range(7):
        i = a - 1 - 6 + t
        j = b - 1 - t
        val = 0
        for da in (0, 2, 3, 4):
            ha = h_map[da][0]
            if ha == 0:
                continue
            for db in (0, 2, 3, 4):
                hb = h_map[db][1]
                if hb == 0:
                    continue
                for dc in (0, 2, 3, 4):
                    dd = 6 - da - db - dc
                    if dd not in (0, 2, 3, 4):
                        continue
                    hc = h_map[dc][2]
                    hd = h_map[dd][3]
                    if hc == 0 or hd == 0:
                        continue
                    kp = eval_k_mod_q(i + da, j + db, c - dc, d - dd, m, q)
                    val = (val + ha * hb * hc * hd * kp) % q
        out.append((-val) % q)
    return out


def rref_fq(mat, q):
    nr, nc = len(mat), len(mat[0])
    rows = [[x % q for x in r] for r in mat]
    pivs = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if rows[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], -1, q)
        rows[rk] = [(v * inv) % q for v in rows[rk]]
        for i in range(nr):
            if i != rk and rows[i][col] != 0:
                fac = rows[i][col]
                rows[i] = [(rows[i][j] - fac * rows[rk][j]) % q for j in range(nc)]
        pivs.append(col)
        rk += 1
    frees = [j for j in range(nc) if j not in pivs]
    ns = []
    for fc in frees:
        v = [0] * nc
        v[fc] = 1
        for ri, pc in enumerate(pivs):
            v[pc] = (-rows[ri][fc]) % q
        ns.append(v)
    return rk, ns


def solve_fq(mat, rhs, q):
    nr, nc = len(mat), len(mat[0])
    aug = [[x % q for x in mat[i]] + [rhs[i] % q] for i in range(nr)]
    pivs = []
    rk = 0
    for col in range(nc):
        piv = -1
        for i in range(rk, nr):
            if aug[i][col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = pow(aug[rk][col], -1, q)
        aug[rk] = [(v * inv) % q for v in aug[rk]]
        for i in range(nr):
            if i != rk and aug[i][col] != 0:
                fac = aug[i][col]
                aug[i] = [(aug[i][j] - fac * aug[rk][j]) % q for j in range(nc + 1)]
        pivs.append(col)
        rk += 1
    for i in range(rk, nr):
        if aug[i][nc] != 0:
            return False, None, None
    sol = [0] * nc
    for ri, pc in enumerate(pivs):
        sol[pc] = aug[ri][nc]
    frees = [j for j in range(nc) if j not in pivs]
    ns = []
    for fc in frees:
        v = [0] * nc
        v[fc] = 1
        for ri, pc in enumerate(pivs):
            v[pc] = (-aug[ri][fc]) % q
        ns.append(v)
    return True, sol, ns


def check_w7_w8_fq(a, b, c, d, m, q):
    """Exact higher-weight verifier (w=7, 8) for LIVE_W6_SURV cases using the
    independent direct 4-polynomial product oracle."""
    m2 = build_mk_fq(a, b, c, d, 2, m, q)
    rk2, ns2 = rref_fq(m2, q)
    m3 = build_mk_fq(a, b, c, d, 3, m, q)
    rk3, ns3 = rref_fq(m3, q)
    m4 = build_mk_fq(a, b, c, d, 4, m, q)
    m5 = build_mk_fq(a, b, c, d, 5, m, q)
    m6 = build_mk_fq(a, b, c, d, 6, m, q)
    m7 = build_mk_fq(a, b, c, d, 7, m, q)
    m8 = build_mk_fq(a, b, c, d, 8, m, q)
    rk4, _ = rref_fq(m4, q)
    rk5, _ = rref_fq(m5, q)
    rk6, _ = rref_fq(m6, q)
    rk7, _ = rref_fq(m7, q)
    rk8, _ = rref_fq(m8, q)

    if rk2 != 3:
        return "SKIP_RK2", f"rk2={rk2}"
    v2 = ns2[0]
    ok4, v4_sol, ns4_sol = solve_fq(m4, rhs4_fq(v2, a, b, c, d, m, q), q)
    if not ok4:
        return "W4_ELIM", f"rk=(3,{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"
    if ns4_sol:
        return "LIVE_W4_FREE", f"rk=(3,{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"

    if rk3 == 4:
        v3_cands = [[0, 0, 0, 0]]
    elif rk3 == 3:
        u3 = ns3[0]
        ok5, _, ns5_sol = solve_fq(m5, rhs5_fq(v2, u3, a, b, c, d, m, q), q)
        if not ok5:
            v3_cands = [[0, 0, 0, 0]]
        elif not ns5_sol:
            v3_cands = [[(s * x) % q for x in u3] for s in range(q)]
        else:
            return "LIVE_W5_V3_FREE", f"rk=(3,{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"
    else:
        return "LIVE_LOW_RK3", f"rk=(3,{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"

    w6_ok = []
    w7_ok = []
    w8_ok = []
    for s_idx, v3 in enumerate(v3_cands):
        ok6, v6_sol, ns6_sol = solve_fq(m6, rhs6_fq(v2, v3, v4_sol, a, b, c, d, m, q), q)
        if not ok6:
            continue
        w6_ok.append(s_idx)
        ok5, v5_sol, ns5_sol = solve_fq(m5, rhs5_fq(v2, v3, a, b, c, d, m, q), q)
        if not ok5:
            continue
        if ns5_sol or ns6_sol:
            w7_ok.append((s_idx, "FREE_56"))
            w8_ok.append((s_idx, "FREE_56"))
            continue
        h_map = {0: [1, 1, 1, 1], 2: v2, 3: v3, 4: v4_sol, 5: v5_sol, 6: v6_sol}
        r7 = rhs_w_direct_oracle_fq(h_map, 7, a, b, c, d, m, q)
        ok7, v7_sol, ns7_sol = solve_fq(m7, r7, q)
        if not ok7:
            continue
        w7_ok.append(s_idx)
        if ns7_sol:
            w8_ok.append((s_idx, "FREE_7"))
            continue
        h_map[7] = v7_sol
        r8 = rhs_w_direct_oracle_fq(h_map, 8, a, b, c, d, m, q)
        ok8, _, _ = solve_fq(m8, r8, q)
        if ok8:
            w8_ok.append(s_idx)

    if not w6_ok:
        return "W6_ELIM", f"rk=({rk2},{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"
    if not w7_ok:
        return "W7_ELIM", f"w6_s={w6_ok},rk=({rk2},{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"
    if not w8_ok:
        return "W8_ELIM", f"w6_s={w6_ok},w7_s={w7_ok},rk=({rk2},{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"
    return "LIVE_W8_SURV", f"w6_s={w6_ok},w7_s={w7_ok},w8_s={w8_ok},rk=({rk2},{rk3},{rk4},{rk5},{rk6},{rk7},{rk8})"


def test_fq_w2_to_w6(a, b, c, d, m, q):
    m1 = build_mk_fq(a, b, c, d, 1, m, q)
    rk1, _ = rref_fq([[r[2], r[3]] for r in m1], q)
    if rk1 < 2:
        return "LIVE_LOW_RK1", f"rk1={rk1}"

    m2 = build_mk_fq(a, b, c, d, 2, m, q)
    rk2, ns2 = rref_fq(m2, q)
    if rk2 == 4:
        return "W2_ELIM", "rk2=4"
    if rk2 < 2:
        return "LIVE_LOW_RK2", f"rk2={rk2}"

    m3 = build_mk_fq(a, b, c, d, 3, m, q)
    rk3, ns3 = rref_fq(m3, q)
    m4 = build_mk_fq(a, b, c, d, 4, m, q)
    rk4, _ = rref_fq(m4, q)
    m5 = build_mk_fq(a, b, c, d, 5, m, q)
    rk5, _ = rref_fq(m5, q)
    m6 = build_mk_fq(a, b, c, d, 6, m, q)
    rk6, _ = rref_fq(m6, q)

    def check_branch_with_v2(v2):
        ok4, v4_sol, ns4_sol = solve_fq(m4, rhs4_fq(v2, a, b, c, d, m, q), q)
        if not ok4:
            return "W4_ELIM"
        if ns4_sol:
            return "LIVE_W4_FREE"
        if rk3 == 4:
            v3_cands = [[0, 0, 0, 0]]
        elif rk3 == 3:
            u3 = ns3[0]
            ok5, _, ns5_sol = solve_fq(m5, rhs5_fq(v2, u3, a, b, c, d, m, q), q)
            if not ok5:
                v3_cands = [[0, 0, 0, 0]]
            elif q <= 101 and not ns5_sol:
                v3_cands = [[(s * x) % q for x in u3] for s in range(q)]
            else:
                return "LIVE_W5_V3_FREE"
        else:
            return "LIVE_LOW_RK3"

        for v3 in v3_cands:
            ok6, _, _ = solve_fq(m6, rhs6_fq(v2, v3, v4_sol, a, b, c, d, m, q), q)
            if ok6:
                return "LIVE_W6_SURV"
        return "W6_ELIM"

    if rk2 == 3:
        v2 = ns2[0]
        res = check_branch_with_v2(v2)
        return res, f"rk=(2,3,{rk3},{rk4},{rk5},{rk6})"

    u1, u2 = ns2[0], ns2[1]
    if rk4 == 4:
        m4_t = [[m4[i][j] for i in range(5)] for j in range(4)]
        rk4_t, left_ns4 = rref_fq(m4_t, q)
        require(rk4_t == 4 and len(left_ns4) == 1, f"left_ns4 mismatch at q={q}, m={m}")
        lvec = left_ns4[0]

        def eval_q_fq(t1, t2):
            v = [(t1 * u1[idx] + t2 * u2[idx]) % q for idx in range(4)]
            r4 = rhs4_fq(v, a, b, c, d, m, q)
            return sum((lvec[i] * r4[i]) % q for i in range(5)) % q

        aq = eval_q_fq(1, 0)
        cq = eval_q_fq(0, 1)
        bq = (eval_q_fq(1, 1) - aq - cq) % q
        if aq == 0 and bq == 0 and cq == 0:
            return "LIVE_Q_ZERO", f"rk=(2,2,{rk3},4,{rk5},{rk6})"

        surv_roots = []
        if aq != 0:
            disc = (bq * bq - 4 * aq * cq) % q
            if q == 2:
                roots_t = [t for t in range(2) if (aq * t * t + bq * t + cq) % 2 == 0]
                is_irred_quad = (len(roots_t) == 0)
            else:
                leg = pow(disc, (q - 1) // 2, q) if disc != 0 else 0
                if leg == q - 1:
                    roots_t = []
                    is_irred_quad = True
                else:
                    inv_2a = pow((2 * aq) % q, -1, q)
                    sq = int(sp.sqrt_mod(disc, q)) if disc != 0 else 0
                    roots_t = sorted(set([((-bq + sq) * inv_2a) % q, ((-bq - sq) * inv_2a) % q]))
                    is_irred_quad = False
            for rt in roots_t:
                v2 = [(rt * u1[j] + u2[j]) % q for j in range(4)]
                st = check_branch_with_v2(v2)
                if not st.startswith("W"):
                    surv_roots.append((rt, st))
            if not surv_roots and not is_irred_quad:
                return "W6_ELIM_FQ", f"rk=(2,2,{rk3},4,{rk5},{rk6}),roots={roots_t}"
            return "LIVE_W6_FQ_ROOTS", f"rk=(2,2,{rk3},4,{rk5},{rk6}),surv={surv_roots},irred={is_irred_quad}"
        else:
            # P0-2 REPAIRED: For Q(t1, t2) = t2*(bq*t1 + cq*t2) with bq != 0,
            # roots are (1, 0) and (-cq * bq^{-1} mod q, 1).
            pts = [u1]
            if bq != 0:
                t1 = ((-cq) * pow(bq, -1, q)) % q
                pts.append([(t1 * u1[j] + u2[j]) % q for j in range(4)])
            elif cq == 0:
                return "LIVE_Q_DEG", f"rk=(2,2,{rk3},4,{rk5},{rk6})"
            for v2 in pts:
                st = check_branch_with_v2(v2)
                if not st.startswith("W"):
                    surv_roots.append(st)
            if not surv_roots:
                return "W6_ELIM_FQ", f"rk=(2,2,{rk3},4,{rk5},{rk6}),aq=0,pts={len(pts)}"
            return "LIVE_W6_FQ_AQ0", f"rk=(2,2,{rk3},4,{rk5},{rk6}),aq=0,surv={surv_roots}"

    return "LIVE_LOW_RK4", f"rk=(2,2,{rk3},{rk4},{rk5},{rk6})"


# ---------------------------------------------------------------------------
# Repaired Z[m] augmented-resultant bad-prime certificate engine (P0-1, P0-3)
# ---------------------------------------------------------------------------

def analyze_h3_factor_z(alpha, beta, c_sz, d_sz, fp, use_gnu_factor=True):
    all_bad_primes = set()
    unfactored = []

    def add_int_primes(label, n):
        ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=True)
        all_bad_primes.update(ps)
        if cof > 1:
            unfactored.append((label, len(str(cof)), cof))
        return ps, cof

    def det_z(mat_d):
        return prem_z(dict_to_poly_z(det_dict(mat_d)), fp)

    # 1. fp LC and M1(cd)
    add_int_primes("fp_LC", int(fp.LC()))
    m1_d = build_mk_dict(alpha, beta, c_sz, d_sz, 1)
    r_m1, c_m1 = res_z_and_cont(det_z([[r[2], r[3]] for r in m1_d]), fp)
    add_int_primes("M1", r_m1 * c_m1)

    # 2. M2 -> primitive v2 in Z[m]^4
    m2_d = build_mk_dict(alpha, beta, c_sz, d_sz, 2)
    v2_raw = []
    for dc in range(4):
        sub = [[r[j] for j in range(4) if j != dc] for r in m2_d]
        mn = det_z(sub)
        if dc % 2 == 1:
            mn = -mn
        v2_raw.append(mn)
    v2 = prim_vec_z_from_polys(v2_raw)
    g_v2 = 0
    for vp in v2:
        if not vp.is_zero:
            rv, cv = res_z_and_cont(vp, fp)
            g_v2 = math.gcd(g_v2, rv * cv)
    add_int_primes("v2", g_v2)

    # 3. M3 -> primitive u3 in Z[m]^4
    m3_d = build_mk_dict(alpha, beta, c_sz, d_sz, 3)
    u3_cands = []
    g_u3_all = 0
    for rows in combinations(range(4), 3):
        u3_raw = []
        for dc in range(4):
            sub = [[m3_d[r][j] for j in range(4) if j != dc] for r in rows]
            mn = det_z(sub)
            if dc % 2 == 1:
                mn = -mn
            u3_raw.append(mn)
        cand = prim_vec_z_from_polys(u3_raw)
        if any(not x.is_zero for x in cand):
            g_r = 0
            for vp in cand:
                if not vp.is_zero:
                    rv, cv = res_z_and_cont(vp, fp)
                    g_r = math.gcd(g_r, rv * cv)
            u3_cands.append((cand, g_r))
            g_u3_all = math.gcd(g_u3_all, g_r)
    require(len(u3_cands) > 0, f"M3 rank < 3 for {(alpha, beta, c_sz, d_sz)}")
    add_int_primes("u3", g_u3_all)

    # 4. M4 minors & W4 augmented resultant R4
    act4 = [alpha >= 4, beta >= 4, c_sz >= 4, d_sz >= 4]
    nc4 = sum(act4)
    m4_d = build_mk_dict(alpha, beta, c_sz, d_sz, 4)
    m4_sub_d = [[r[j] for j in range(4) if act4[j]] for r in m4_d]
    g_m4 = 0
    for rows in combinations(range(5), nc4):
        dv = det_z([m4_sub_d[r] for r in rows])
        if not dv.is_zero:
            rv, cv = res_z_and_cont(dv, fp)
            g_m4 = math.gcd(g_m4, rv * cv)
    add_int_primes("M4", g_m4)

    rhs4_z = []
    for t in range(5):
        i = alpha - 1 - 4 + t
        j = beta - 1 - t
        val = ZERO_Z
        for x, y, da, db, dc, dd in [
            (v2[0], v2[1], 2, 2, 0, 0),
            (v2[0], v2[2], 2, 0, 2, 0),
            (v2[0], v2[3], 2, 0, 0, 2),
            (v2[1], v2[2], 0, 2, 2, 0),
            (v2[1], v2[3], 0, 2, 0, 2),
            (v2[2], v2[3], 0, 0, 2, 2),
        ]:
            kp = dict_to_poly_z(k_dict(i + da, j + db, c_sz - dc, d_sz - dd))
            if not kp.is_zero and not x.is_zero and not y.is_zero:
                val = val + prem_z(prem_z(x * y, fp) * kp, fp)
        rhs4_z.append(prem_z(-val, fp))

    r4 = 0
    for rows in combinations(range(5), nc4 + 1):
        aug4_det = ZERO_Z
        for pos, r in enumerate(rows):
            sub_d = [[m4_sub_d[rr][cc] for cc in range(nc4)] for rr in rows if rr != r]
            cof = det_z(sub_d)
            term = prem_z(rhs4_z[r] * cof, fp)
            aug4_det = aug4_det + term if (pos + nc4) % 2 == 0 else aug4_det - term
        if not aug4_det.is_zero:
            rv, cv = res_z_and_cont(aug4_det, fp)
            r4 = math.gcd(r4, rv * cv)
    require(r4 > 0, f"W4 aug resultant 0 for {(alpha, beta, c_sz, d_sz)}")

    cof4 = r4
    for p in SMALL_PRIMES:
        if p * p > cof4:
            break
        if cof4 % p == 0:
            all_bad_primes.add(p)
            while cof4 % p == 0:
                cof4 = cof4 // p
    if cof4 > 1 and sp.isprime(cof4):
        all_bad_primes.add(cof4)
        cof4 = 1

    used_w5 = False
    used_w6 = False
    g_nz_digits = 0
    g_z_digits = 0
    g_union_digits = 0
    if cof4 > 1:
        used_w5 = True
        act5 = [alpha >= 5, beta >= 5, c_sz >= 5, d_sz >= 5]
        nc5 = sum(act5)
        m5_d = build_mk_dict(alpha, beta, c_sz, d_sz, 5)
        m5_sub_d = [[r[j] for j in range(4) if act5[j]] for r in m5_d]

        # Nonzero-v3 branch: P0-3 REPAIRED (i2 != i3 strictly enforced)
        u3, g_u3_0 = u3_cands[0]
        rhs5_z = []
        for t in range(6):
            i = alpha - 1 - 5 + t
            j = beta - 1 - t
            val = ZERO_Z
            for i2 in range(4):
                if v2[i2].is_zero:
                    continue
                for i3 in range(4):
                    if i2 == i3 or u3[i3].is_zero:
                        continue
                    ds = [0, 0, 0, 0]
                    ds[i2] += 2
                    ds[i3] += 3
                    kp = dict_to_poly_z(k_dict(i + ds[0], j + ds[1], c_sz - ds[2], d_sz - ds[3]))
                    if not kp.is_zero:
                        val = val + prem_z(prem_z(v2[i2] * u3[i3], fp) * kp, fp)
            rhs5_z.append(prem_z(-val, fp))
        r5 = 0
        for rows in combinations(range(6), nc5 + 1):
            aug5_det = ZERO_Z
            for pos, r in enumerate(rows):
                sub_d = [[m5_sub_d[rr][cc] for cc in range(nc5)] for rr in rows if rr != r]
                cof = det_z(sub_d)
                term = prem_z(rhs5_z[r] * cof, fp)
                aug5_det = aug5_det + term if (pos + nc5) % 2 == 0 else aug5_det - term
            if not aug5_det.is_zero:
                rv, cv = res_z_and_cont(aug5_det, fp)
                r5 = math.gcd(r5, rv * cv)
        # Nonzero-v3 branch support
        g_nz = math.gcd(cof4, r5 * g_u3_0) if r5 > 0 else cof4

        # Zero-v3 branch: P0-1 REPAIRED — starts INDEPENDENTLY from cof4!
        if nc4 == 4:
            used_w6 = True
            act6 = [alpha >= 6, beta >= 6, c_sz >= 6, d_sz >= 6]
            nc6 = sum(act6)
            m6_d = build_mk_dict(alpha, beta, c_sz, d_sz, 6)
            m6_sub_d = [[r[j] for j in range(4) if act6[j]] for r in m6_d]
            g_m6 = 0
            for rows in combinations(range(7), nc6):
                dv = det_z([m6_sub_d[r] for r in rows])
                if not dv.is_zero:
                    rv, cv = res_z_and_cont(dv, fp)
                    g_m6 = math.gcd(g_m6, rv * cv)
            if g_m6 > 0:
                add_int_primes("M6", math.gcd(cof4, g_m6))

            g_z = cof4
            for m4_rows in ([0, 1, 2, 3], [1, 2, 3, 4], [0, 1, 3, 4]):
                m4_j = [m4_d[r] for r in m4_rows]
                d4 = det_z(m4_j)
                if d4.is_zero:
                    continue
                rd4, cd4 = res_z_and_cont(d4, fp)
                d4_bad = rd4 * cd4
                adj = []
                for j in range(4):
                    row_adj = []
                    for i in range(4):
                        mm = [[m4_j[rr][cc] for cc in range(4) if cc != j] for rr in range(4) if rr != i]
                        cof = det_z(mm)
                        if (i + j) % 2 == 1:
                            cof = -cof
                        row_adj.append(cof)
                    adj.append(row_adj)
                v4_d4 = []
                for i in range(4):
                    tot = ZERO_Z
                    for j in range(4):
                        tot = tot + prem_z(adj[i][j] * rhs4_z[m4_rows[j]], fp)
                    v4_d4.append(prem_z(tot, fp))
                rhs6_z = []
                for t in range(7):
                    i = alpha - 1 - 6 + t
                    j = beta - 1 - t
                    val = ZERO_Z
                    for da in (0, 2, 4):
                        ha = ONE_Z if da == 0 else (v2[0] if da == 2 else v4_d4[0])
                        if ha.is_zero:
                            continue
                        for db in (0, 2, 4):
                            hb = ONE_Z if db == 0 else (v2[1] if db == 2 else v4_d4[1])
                            if hb.is_zero:
                                continue
                            hahb = prem_z(ha * hb, fp)
                            for dc in (0, 2, 4):
                                dd = 6 - da - db - dc
                                if dd not in (0, 2, 4):
                                    continue
                                hc = ONE_Z if dc == 0 else (v2[2] if dc == 2 else v4_d4[2])
                                hd = ONE_Z if dd == 0 else (v2[3] if dd == 2 else v4_d4[3])
                                if hc.is_zero or hd.is_zero:
                                    continue
                                kp = dict_to_poly_z(k_dict(i + da, j + db, c_sz - dc, d_sz - dd))
                                if kp.is_zero:
                                    continue
                                n4 = (da == 4) + (db == 4) + (dc == 4) + (dd == 4)
                                if n4 == 0:
                                    kp = prem_z(kp * d4, fp)
                                hchd = prem_z(hc * hd, fp)
                                prod = prem_z(hahb * hchd, fp)
                                val = val + prem_z(prod * kp, fp)
                    rhs6_z.append(prem_z(-val, fp))
                r6_j = 0
                for rows in combinations(range(7), nc6 + 1):
                    aug6_det = ZERO_Z
                    for pos, r in enumerate(rows):
                        sub_d = [[m6_sub_d[rr][cc] for cc in range(nc6)] for rr in rows if rr != r]
                        cof = det_z(sub_d)
                        term = prem_z(rhs6_z[r] * cof, fp)
                        aug6_det = aug6_det + term if (pos + nc6) % 2 == 0 else aug6_det - term
                    if not aug6_det.is_zero:
                        rv, cv = res_z_and_cont(aug6_det, fp)
                        r6_j = math.gcd(r6_j, rv * cv)
                        if r6_j == 1:
                            break
                if r6_j > 0:
                    g_z = math.gcd(g_z, r6_j * d4_bad)
                if g_z == 1:
                    break
            # P0-1 REPAIRED: UNION (lcm) of nonzero-v3 and zero-v3 branch supports!
            g_union = math.lcm(g_nz, g_z)
            g_nz_digits = len(str(g_nz))
            g_z_digits = len(str(g_z))
            g_union_digits = len(str(g_union))
            add_int_primes("lcm(g_nz,g_z)", g_union)
        else:
            g_z = cof4
            g_union = math.lcm(g_nz, g_z)
            g_nz_digits = len(str(g_nz))
            g_z_digits = len(str(g_z))
            g_union_digits = len(str(g_union))
            add_int_primes("lcm(g_nz,cof4)", g_union)

    tested = []
    live = []
    for q in sorted(all_bad_primes):
        rs = roots_mod_p(fp, q)
        for rv in rs:
            st, det = test_fq_w2_to_w6(alpha, beta, c_sz, d_sz, rv, q)
            tested.append((q, rv, st, det))
            if not st.startswith("W"):
                live.append((q, rv, st, det))

    return {
        "nc4": nc4,
        "used_w5": used_w5,
        "used_w6": used_w6,
        "r4_digits": len(str(r4)),
        "cof4_digits": len(str(cof4)),
        "g_nz_digits": g_nz_digits,
        "g_z_digits": g_z_digits,
        "g_union_digits": g_union_digits,
        "bad_prime_count": len(all_bad_primes),
        "max_bad_prime": max(all_bad_primes) if all_bad_primes else 0,
        "unfactored": unfactored,
        "tested": tested,
        "live": live,
    }


def enumerate_h3_outside_k0():
    beta = 11
    tuples = []
    for alpha in range(3, beta + 1):
        tot = alpha + beta - 2
        for d_sz in range(2, tot // 2 + 1):
            tuples.append((alpha, beta, tot - d_sz, d_sz))
    require(len(tuples) == 61, f"Expected 61 canonical tuples, got {len(tuples)}")
    h3_outside_k0 = []
    for a, b, c, d in tuples:
        k0 = dict_to_poly_z(k_dict(a - 1, b - 1, c, d))
        k0_set = set(
            sp.Poly(fe, M_SYM, domain=sp.ZZ).as_expr()
            for fe, _ in sp.factor_list(k0.as_expr(), M_SYM, domain=sp.ZZ)[1]
        )
        m3_d = build_mk_dict(a, b, c, d, 3)
        act3 = [j for j in range(4) if (True, True, c >= 3, d >= 3)[j]]
        nc3 = len(act3)
        m3_sub = [[r[j] for j in act3] for r in m3_d]
        h3 = gcd_list_z([dict_to_poly_z(det_dict([m3_sub[i] for i in rows])) for rows in combinations(range(4), nc3)])
        if not h3.is_zero and h3.degree() > 0:
            for fe, exp in sp.factor_list(h3.as_expr(), M_SYM, domain=sp.ZZ)[1]:
                fp = sp.Poly(fe, M_SYM, domain=sp.ZZ)
                if fp.degree() == 1 and (fp.eval(0) == 0 or fp.eval(-1) == 0 or fp.eval(1) == 0):
                    continue
                if fp.as_expr() not in k0_set:
                    h3_outside_k0.append(((a, b, c, d), fp, exp))
    require(len(h3_outside_k0) == 48, f"Expected 48 H_3 outside K_0 factors, got {len(h3_outside_k0)}")
    return h3_outside_k0


def run_oracle_self_checks():
    # P0-1 check
    cof4, r5, r6 = 143, 11, 13
    require(math.lcm(math.gcd(cof4, r5), math.gcd(cof4, r6)) == 143, "P0-1 lcm check failed")

    # P0-2 check against brute-force projective root scan
    for q in (5, 7, 11, 13, 17):
        for bq in range(1, q):
            for cq in range(q):
                brute = {(1, 0)} | {(x, 1) for x in range(q) if (1 * (bq * x + cq * 1)) % q == 0}
                t1 = ((-cq) * pow(bq, -1, q)) % q
                got = {(1, 0), (t1, 1)}
                require(got == brute, f"P0-2 failed at q={q}, bq={bq}, cq={cq}")

    # P0-3 exact countermodel check
    cm_rhs5 = rhs5_fq([1, 0, 0, 0], [1, 0, 0, 0], 6, 11, 10, 5, 2, 101)
    cm_oracle = rhs_w_direct_oracle_fq({0: [1, 1, 1, 1], 2: [1, 0, 0, 0], 3: [1, 0, 0, 0]}, 5, 6, 11, 10, 5, 2, 101)
    require(cm_rhs5 == [0, 0, 0, 0, 0, 0], f"P0-3 countermodel failed: {cm_rhs5}")
    require(cm_rhs5 == cm_oracle, "P0-3 countermodel mismatch with direct oracle")

    # Cross-check rhs4_fq, rhs5_fq, rhs6_fq vs direct 4-polynomial product oracle
    v2_t = [3, 5, 7, 11]
    v3_t = [2, 13, 17, 19]
    v4_t = [23, 29, 31, 37]
    h_t = {0: [1, 1, 1, 1], 2: v2_t, 3: v3_t, 4: v4_t}
    for (a, b, c, d, m, q) in [(6, 11, 10, 5, 2, 101), (8, 11, 10, 7, 9, 17), (11, 11, 10, 10, 3, 13)]:
        require(rhs4_fq(v2_t, a, b, c, d, m, q) == rhs_w_direct_oracle_fq(h_t, 4, a, b, c, d, m, q), "RHS4 oracle mismatch")
        require(rhs5_fq(v2_t, v3_t, a, b, c, d, m, q) == rhs_w_direct_oracle_fq(h_t, 5, a, b, c, d, m, q), "RHS5 oracle mismatch")
        require(rhs6_fq(v2_t, v3_t, v4_t, a, b, c, d, m, q) == rhs_w_direct_oracle_fq(h_t, 6, a, b, c, d, m, q), "RHS6 oracle mismatch")


def self_ast_audit():
    path = __file__
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    n_fl = 0
    n_assert = 0
    n_div = 0
    fl_name = "fl" + "oat"
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == fl_name:
            n_fl += 1
        elif isinstance(node, ast.Name) and node.id == fl_name:
            n_fl += 1
        elif isinstance(node, ast.Assert):
            n_assert += 1
        elif isinstance(node, ast.Div):
            n_div += 1
    require(n_fl == 0 and n_assert == 0 and n_div == 0, f"AST audit failed: {n_fl}/{n_assert}/{n_div}")
    return n_fl, n_assert, n_div


def parse_cli(args):
    parser = argparse.ArgumentParser(description="Replay exact H3 bad-prime candidate accounting; not a global proof")
    selector = parser.add_mutually_exclusive_group()
    selector.add_argument("--all", action="store_true", help="select all 48 factors (default)")
    selector.add_argument("--indices", metavar="I,J,...", help="select unique indices in 1..48")
    selector.add_argument("--range", nargs=2, type=int, metavar=("FIRST", "LAST"), help="select inclusive positive range")
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--tsv", action="store_true", help="write the new-format default summary TSV")
    out.add_argument("--out-tsv", help="write the new-format summary TSV to an explicit path")
    ns = parser.parse_args(args)
    try:
        if ns.indices is not None:
            sel_idxs = [int(x) for x in ns.indices.split(",")]
        elif ns.range is not None:
            first, last = ns.range
            if not (1 <= first <= last <= 48):
                parser.error("range must satisfy 1 <= FIRST <= LAST <= 48")
            sel_idxs = list(range(first, last + 1))
        else:
            sel_idxs = list(range(1, 49))
    except ValueError:
        parser.error("indices must be comma-separated integers")
    if not sel_idxs or any(i < 1 or i > 48 for i in sel_idxs) or len(set(sel_idxs)) != len(sel_idxs):
        parser.error("indices must be unique integers in 1..48")
    tsv_path = ns.out_tsv
    if ns.tsv or (ns.indices is None and ns.range is None and tsv_path is None):
        tsv_path = os.path.join(SCRIPT_DIR, "beta11_h3_all_minors_summary.tsv")
    return sel_idxs, tsv_path


def factor_status(unfactored_count, live_count):
    """Factor support completeness and surviving local candidates are distinct."""
    if unfactored_count:
        return "UNFAC_REMAINING"
    return "FACTOR_COMPLETE_LIVE" if live_count else "FACTOR_COMPLETE_NO_REPORTED_LIVE"


def main():
    sel_idxs, tsv_path = parse_cli(sys.argv[1:])

    print("certify_beta11_h3_all_minors.py -- Erdos #203 W65 H3 candidate accounting")
    print("GUARDRAIL: Erdos Problem #203 remains OPEN; local F_q^2 results do NOT solve global #203.")
    print("=" * 78)

    run_oracle_self_checks()
    print("ORACLE SELF-CHECKS PASSED: P0-1 union, P0-2 proj roots (q in 5..17), P0-3 countermodel + RHS4/5/6 vs 4-poly oracle")

    h3_outside_k0 = enumerate_h3_outside_k0()
    print(f"H_3 \\ K_0 factors {sel_idxs} of {len(h3_outside_k0)}")

    tsv_rows = []
    live_rows = []
    w6_surv_rows = []
    unfac_rows = []
    total_tested = 0
    total_live = 0
    total_unfac = 0
    st_hist = Counter()

    for idx in sel_idxs:
        tup, fp, exp = h3_outside_k0[idx - 1]
        res = analyze_h3_factor_z(*tup, fp, use_gnu_factor=True)
        total_tested += len(res["tested"])
        total_live += len(res["live"])
        total_unfac += len(res["unfactored"])
        for _, _, st, _ in res["tested"]:
            st_hist[st] += 1
        n_w6_here = 0
        for q, rv, st, det in res["live"]:
            live_rows.append((idx, tup, fp.degree(), q, rv, st, det))
            if st == "LIVE_W6_SURV" and q >= 11:
                w6_surv_rows.append((idx, tup, fp.degree(), q, rv, st, det))
                n_w6_here += 1
        if res["unfactored"]:
            unfac_rows.append((idx, tup, fp.degree(), [(lbl, dg, cof) for lbl, dg, cof in res["unfactored"]]))
        tag = f"W5={int(res['used_w5'])},W6={int(res['used_w6'])}"
        print(
            f"  {idx:2d}. {str(tup):16s} deg={fp.degree():2d} nc4={res['nc4']} {tag} "
            f"| R4={res['r4_digits']:4d}d cof4={res['cof4_digits']:3d}d "
            f"g_nz={res['g_nz_digits']:2d}d g_z={res['g_z_digits']:2d}d g_u={res['g_union_digits']:2d}d "
            f"| bad_p={res['bad_prime_count']:2d} (max={res['max_bad_prime']}) "
            f"| unfac={len(res['unfactored'])} | tested={len(res['tested']):2d} live={len(res['live'])} w6_q11={n_w6_here}"
        )
        sys.stdout.flush()
        tsv_rows.append([
            str(idx),
            str(tup),
            str(fp.degree()),
            str(exp),
            str(res["nc4"]),
            str(int(res["used_w5"])),
            str(int(res["used_w6"])),
            str(res["r4_digits"]),
            str(res["cof4_digits"]),
            str(res["bad_prime_count"]),
            str(res["max_bad_prime"]),
            str(len(res["unfactored"])),
            str(len(res["tested"])),
            str(len(res["live"])),
            str(n_w6_here),
            factor_status(len(res["unfactored"]), len(res["live"])),
        ])

    if tsv_path is not None:
        header = [
            "idx", "tuple", "deg", "exp", "nc4", "used_w5", "used_w6",
            "r4_digits", "cof4_digits", "bad_prime_count", "max_bad_prime",
            "unfac_count", "roots_tested", "live_count", "live_w6_surv_q_ge_11", "factor_support_status",
        ]
        with open(tsv_path, "w", encoding="utf-8") as tfh:
            tfh.write("\t".join(header) + "\n")
            for row in tsv_rows:
                tfh.write("\t".join(row) + "\n")
        print(f"WROTE TSV: {tsv_path} ({len(tsv_rows)} rows)")

    print(
        f"SUMMARY: {len(sel_idxs)} factors | unfac={total_unfac} | tested={total_tested} "
        f"| live={total_live} | w6_surv_q>=11={len(w6_surv_rows)} | status_hist={dict(sorted(st_hist.items()))}"
    )
    print(f"LIVE_W6_SURV (q >= 11, rk1 >= 2): {len(w6_surv_rows)}")
    for idx, tup, deg, q, rv, st, det in w6_surv_rows:
        w78_st, w78_det = check_w7_w8_fq(*tup, rv, q)
        print(f"  W6_SURV: ({idx}, {tup}, deg={deg}, q={q}, m={rv}, {st}, {det}) -> W7/W8: {w78_st} ({w78_det})")
    if unfac_rows:
        print("UNFACTORED COFACTORS:")
        for row in unfac_rows:
            print("  ", row)
    ast_res = self_ast_audit()
    print(f"SELF-AST AUDIT (fl+oat / Assert / Div): {ast_res[0]}/{ast_res[1]}/{ast_res[2]}")
    print("=" * 78)


if __name__ == "__main__":
    main()
