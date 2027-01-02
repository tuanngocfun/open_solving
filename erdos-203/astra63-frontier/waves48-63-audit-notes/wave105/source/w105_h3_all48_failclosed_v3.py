#!/usr/bin/env python3
"""
Portable Fail-Closed Engine v3: w105_h3_all48_failclosed_v3.py
Issue #4 (Wave 105 Track 5): Fail-Closed All-48 H3 Engine v3 (Strict Selection & Full-48 Replay)

Ports and integrates the P0-1, P0-2, and P0-3 local algebra repairs directly
into the exact beta11 H3 all-minors / augmented-resultant / F_q^2 engine.

Repairs integrated:
  - P0-1: Branch UNION (lcm(g_nz, g_z)), NOT intersection (gcd).
          Nonzero-v3 branch: g_nz = gcd(cof4, r5 * g_u3_0) (or cof4 if r5 == 0).
          Zero-v3 branch: g_z starts independently from cof4 and applies only
          valid v3 == 0 R6 constraints with rank exceptions d4_bad.
  - P0-2: Degenerate quadratic projective root for Q(t1, t2) = t2*(bq*t1 + cq*t2)
          with bq != 0 fixed to [(1, 0), ((-cq * pow(bq, -1, q)) % q, 1)].
  - P0-3: Repeated-factor exclusion (i2 != i3) in both rhs5_fq and rhs5_z,
          verified against an independent direct 4-polynomial product oracle
          in F_q[x, y, eps2, eps3] / (eps2^2, eps3^2).

Portability & safety invariants:
  - ZERO hardcoded temporary paths.
  - Optional --out <path> writes the complete JSON ledger (creates parent dirs).
  - ZERO assert statements (-B and -BO safe with exact parity).
  - ZERO bare except clauses.
  - Pure exact integer / SymPy arithmetic (no floating point, no true division).
"""

import argparse
import ast
from collections import Counter
from decimal import Decimal, InvalidOperation
from itertools import combinations, product
import json
import math
import os
import random
import subprocess
import sys
import time
import warnings
import sympy as sp

ERR_UNFACTORED_COFACTOR = "W104_H3_ERR_UNFACTORED_COFACTOR"
ERR_PINNED_SUPPORT_INVALID = "W104_H3_ERR_PINNED_SUPPORT_INVALID"
ERR_INVALID_SELECTION = "W105_H3_ERR_INVALID_SELECTION"


M_SYM = sp.Symbol("m")
ZERO_Z = sp.Poly(0, M_SYM, domain=sp.ZZ)
ONE_Z = sp.Poly(1, M_SYM, domain=sp.ZZ)
SMALL_PRIMES = list(sp.primerange(2, 50000))

KNOWN_FACTOR_CERTIFICATES = {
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


# ---------------------------------------------------------------------------
# P0-1, P0-2, P0-3 Core Repaired Functions
# ---------------------------------------------------------------------------

def lcm_support(a, b):
    """Exact non-negative integer lcm (0 treated as absorbing wildcard support)."""
    a = abs(int(a))
    b = abs(int(b))
    if a == 0 or b == 0:
        return 0
    return (a // math.gcd(a, b)) * b


def union_branches_repaired(cof4, nonzero_constraints, zero_constraints,
                            nonzero_rank_exc=1, zero_rank_exc=1):
    """P0-1 repaired disjunctive branch support combiner (union via lcm)."""
    cof4 = abs(int(cof4))
    nz_exc = abs(int(nonzero_rank_exc))
    z_exc = abs(int(zero_rank_exc))

    g_nz = cof4
    for c in nonzero_constraints:
        c = abs(int(c))
        if c > 0 and nz_exc > 0:
            g_nz = math.gcd(g_nz, c * nz_exc)

    g_0 = cof4
    for c in zero_constraints:
        c = abs(int(c))
        if c > 0 and z_exc > 0:
            g_0 = math.gcd(g_0, c * z_exc)

    if g_nz == 0 or g_0 == 0:
        return cof4 if cof4 > 0 else 0
    return lcm_support(g_nz, g_0)


def intersect_branches_buggy(cof4, nonzero_constraints, zero_constraints):
    """Reproduces the buggy Wave 63 intersection (gcd) across incompatible branches."""
    g = abs(int(cof4))
    for c in nonzero_constraints:
        c = abs(int(c))
        if c > 0:
            g = math.gcd(g, c)
    for c in zero_constraints:
        c = abs(int(c))
        if c > 0:
            g = math.gcd(g, c)
    return g


def eval_q_homog(t1, t2, bq, cq, q):
    """Evaluate Q(t1, t2) = t2 * (bq*t1 + cq*t2) mod q."""
    return (t2 * (bq * t1 + cq * t2)) % q


def projective_roots_repaired(bq, cq, q):
    """P0-2 repaired projective roots of Q(t1, t2) = t2 * (bq*t1 + cq*t2) mod q."""
    bq_m = bq % q
    cq_m = cq % q
    if bq_m == 0:
        if cq_m == 0:
            return None
        return [(1, 0)]
    inv_bq = pow(bq_m, -1, q)
    t1_finite = ((-cq_m) * inv_bq) % q
    return [(1, 0), (t1_finite, 1)]


def projective_roots_buggy(bq, cq, q):
    """Reproduces the buggy Wave 63 swapped-coordinate root (1, -cq/bq)."""
    bq_m = bq % q
    cq_m = cq % q
    if bq_m == 0:
        if cq_m == 0:
            return None
        return [(1, 0)]
    inv_bq = pow(bq_m, -1, q)
    t2_wrong = ((-cq_m) * inv_bq) % q
    return [(1, 0), (1, t2_wrong)]


# ---------------------------------------------------------------------------
# Exact Z[m] Polynomial & Matrix Helpers
# ---------------------------------------------------------------------------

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
    """Exact remainder mod fp when fp is monic (LC == 1); identity otherwise."""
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
    res_val = abs(int(sp.resultant(prim, fp, M_SYM, domain=sp.ZZ)))
    return res_val, cont


def _parse_positive_int_token(tok, ctx):
    if isinstance(tok, bool):
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: boolean value in {ctx}")
    if isinstance(tok, int):
        val = tok
    elif isinstance(tok, str):
        s = tok.strip()
        if not s or not s.isdigit():
            raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: non-integer token {tok!r} in {ctx}")
        val = int(s)
    else:
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: unsupported token type in {ctx}")
    if val <= 1:
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: non-prime integer {val} <= 1 in {ctx}")
    return val


def load_and_verify_pinned_support(path):
    """Load and deterministically verify pinned prime-support JSON.
    Rejects malformed JSON, non-integers, or composite hints with W104_H3_ERR_PINNED_SUPPORT_INVALID.
    """
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: cannot read {path}: {exc}") from exc

    global_primes = set()
    per_row = {}

    if isinstance(data, list):
        for tok in data:
            p = _parse_positive_int_token(tok, "top-level list")
            if not sp.isprime(p):
                raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: composite hint {p} in top-level list")
            global_primes.add(p)
        return sorted(global_primes), per_row

    if not isinstance(data, dict):
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: root JSON must be object or list")

    if "primes" in data:
        if not isinstance(data["primes"], list):
            raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: 'primes' must be a list")
        for tok in data["primes"]:
            p = _parse_positive_int_token(tok, "primes")
            if not sp.isprime(p):
                raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: composite hint {p} in 'primes'")
            global_primes.add(p)

    if "rows" in data:
        rows_obj = data["rows"]
        if not isinstance(rows_obj, dict):
            raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: 'rows' must be an object mapping index -> entry")
        for k, entry in rows_obj.items():
            if not str(k).isdigit():
                raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: invalid row key {k!r}")
            ridx = int(k)
            if isinstance(entry, list):
                raw_ps = entry
            elif isinstance(entry, dict):
                raw_ps = entry.get("bad_primes", entry.get("primes"))
                if not isinstance(raw_ps, list):
                    raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: row {ridx} missing prime list")
            else:
                raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: row {ridx} entry must be list or object")
            rset = set()
            for tok in raw_ps:
                p = _parse_positive_int_token(tok, f"row {ridx}")
                if not sp.isprime(p):
                    raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: composite hint {p} in row {ridx}")
                rset.add(p)
                global_primes.add(p)
            per_row[ridx] = sorted(rset)

    if "row_32_cofactor_certificate" in data and isinstance(data["row_32_cofactor_certificate"], dict):
        cert = data["row_32_cofactor_certificate"]
        prod_s = cert.get("product")
        facs = cert.get("factors")
        if prod_s is not None and isinstance(facs, list):
            prod_target = _parse_positive_int_token(prod_s, "row_32_cofactor_certificate.product")
            rebuilt = 1
            for tok in facs:
                p = _parse_positive_int_token(tok, "row_32_cofactor_certificate.factors")
                if not sp.isprime(p):
                    raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: composite factor {p} in row_32_cofactor_certificate")
                rebuilt = rebuilt * p
            if rebuilt != prod_target:
                raise ValueError(
                    f"{ERR_PINNED_SUPPORT_INVALID}: row_32_cofactor_certificate product mismatch "
                    f"({rebuilt} != {prod_target})"
                )

    if not global_primes:
        raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: no verified primes found in {path}")
    return sorted(global_primes), per_row


def parse_max_factor_ms(raw_sec):
    """Parse --max-factor-sec into non-negative integer milliseconds without using float."""
    if raw_sec is None:
        return None
    try:
        dec = Decimal(str(raw_sec).strip())
    except InvalidOperation as exc:
        raise ValueError(f"Invalid --max-factor-sec value: {raw_sec!r}") from exc
    if dec < 0:
        raise ValueError(f"--max-factor-sec must be >= 0, got {raw_sec!r}")
    return int(dec * Decimal(1000))


def _remaining_timeout_sec(deadline_ns):
    if deadline_ns is None:
        return 8
    rem_ns = deadline_ns - time.monotonic_ns()
    if rem_ns <= 0:
        return 0
    return max(1, (rem_ns + 999999999) // 1000000000)


def gnu_factor_verified(n, timeout_s=8):
    if timeout_s <= 0:
        return None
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
    except (subprocess.SubprocessError, OSError, ValueError):
        return None


def ecm_factor_one(n, b1=50000, max_curves=500, timeout_s=60):
    if timeout_s <= 0 or not os.path.exists(GMP_ECM_BIN):
        return None
    try:
        proc = subprocess.run(
            [GMP_ECM_BIN, str(n), str(b1), str(max_curves), "6"],
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        line = proc.stdout.strip()
        if line.startswith("FOUND"):
            p = int(line.split()[-1])
            if 1 < p < n and n % p == 0:
                return p
    except (subprocess.SubprocessError, OSError, ValueError):
        return None
    return None


def strip_and_factor(n, use_gnu_factor=True, use_ecm=True, pinned_primes=None,
                     deadline_ns=None, allow_large_sympy=True):
    """Exact prime factorization of positive integer n.
    Returns (prime_set, unfactored_cofactor).
    Every returned prime is verified by sympy.isprime and exact product equality is enforced.
    """
    orig_n = abs(int(n))
    if orig_n <= 1:
        return set(), 1

    rem = orig_n
    factor_mult = {}

    def record_factor(p_int):
        nonlocal rem
        if p_int <= 1 or not sp.isprime(p_int) or rem % p_int != 0:
            raise RuntimeError(f"{ERR_UNFACTORED_COFACTOR}: invalid factor {p_int} for {orig_n}")
        cnt = 0
        while rem % p_int == 0:
            rem = rem // p_int
            cnt += 1
        factor_mult[p_int] = factor_mult.get(p_int, 0) + cnt

    for p in SMALL_PRIMES:
        if p * p > rem:
            break
        if rem % p == 0:
            record_factor(p)
        if rem == 1:
            break

    if rem > 1 and pinned_primes:
        for hp in pinned_primes:
            if hp <= 1:
                raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: non-prime hint {hp}")
            if rem % hp == 0:
                if not sp.isprime(hp):
                    raise ValueError(f"{ERR_PINNED_SUPPORT_INVALID}: composite hint {hp}")
                record_factor(hp)
            if rem == 1:
                break

    stack = [rem] if rem > 1 else []
    cof = 1
    while stack:
        cur = stack.pop()
        if cur <= 1:
            continue
        if sp.isprime(cur):
            factor_mult[cur] = factor_mult.get(cur, 0) + 1
            continue
        if use_gnu_factor or allow_large_sympy:
            if cur in KNOWN_FACTOR_CERTIFICATES:
                cert_ps = KNOWN_FACTOR_CERTIFICATES[cur]
                prod = 1
                all_ok = True
                for cp in cert_ps:
                    if not sp.isprime(cp):
                        all_ok = False
                        break
                    prod = prod * cp
                require(all_ok and prod == cur, f"{ERR_UNFACTORED_COFACTOR}: Bad KNOWN_FACTOR_CERTIFICATES for {cur}")
                for cp in cert_ps:
                    factor_mult[cp] = factor_mult.get(cp, 0) + 1
                continue
            divided = False
            for cert_list in KNOWN_FACTOR_CERTIFICATES.values():
                for kp in cert_list:
                    if cur % kp == 0 and sp.isprime(kp):
                        cnt = 0
                        while cur % kp == 0:
                            cur = cur // kp
                            cnt += 1
                        factor_mult[kp] = factor_mult.get(kp, 0) + cnt
                        if cur > 1:
                            stack.append(cur)
                        divided = True
                        break
                if divided:
                    break
            if divided:
                continue
        if use_gnu_factor and len(str(cur)) <= 70:
            rem_t = _remaining_timeout_sec(deadline_ns)
            if rem_t > 0:
                gnu_ps = gnu_factor_verified(cur, timeout_s=min(8, rem_t))
                if gnu_ps is not None:
                    tmp_c = cur
                    for gp in sorted(gnu_ps):
                        cnt = 0
                        while tmp_c % gp == 0:
                            tmp_c = tmp_c // gp
                            cnt += 1
                        if cnt > 0:
                            factor_mult[gp] = factor_mult.get(gp, 0) + cnt
                    if tmp_c == 1:
                        continue
                    stack.append(tmp_c)
                    continue
        if allow_large_sympy and len(str(cur)) <= 24:
            if deadline_ns is None or time.monotonic_ns() < deadline_ns:
                fac = sp.factorint(cur)
            else:
                fac = {}
        else:
            fac = sp.factorint(cur, limit=50000) if (deadline_ns is None or time.monotonic_ns() < deadline_ns) else {}
        progressed = False
        for p, e in fac.items():
            pi = int(p)
            if sp.isprime(pi) and e >= 1 and cur % pi == 0:
                cnt = 0
                while cur % pi == 0:
                    cur = cur // pi
                    cnt += 1
                factor_mult[pi] = factor_mult.get(pi, 0) + cnt
                progressed = True
        if progressed:
            if cur > 1:
                stack.append(cur)
            continue
        if use_ecm and len(str(cur)) <= 90:
            rem_t = _remaining_timeout_sec(deadline_ns)
            if rem_t > 0:
                ep = ecm_factor_one(cur, b1=50000, max_curves=500, timeout_s=min(60, rem_t))
                if ep is not None:
                    stack.append(ep)
                    stack.append(cur // ep)
                    continue
        cof = cof * cur

    # Exact product verification invariant
    rebuilt = cof
    for p_int, exp_int in factor_mult.items():
        if exp_int <= 0 or not sp.isprime(p_int):
            raise RuntimeError(f"{ERR_UNFACTORED_COFACTOR}: prime verification failed for {p_int}")
        rebuilt = rebuilt * (p_int ** exp_int)
    if rebuilt != orig_n:
        raise RuntimeError(f"{ERR_UNFACTORED_COFACTOR}: product mismatch ({rebuilt} != {orig_n})")

    return set(factor_mult.keys()), cof

def roots_mod_p(fp, q):
    coeffs = [int(c) % q for c in fp.all_coeffs()]
    while coeffs and coeffs[0] == 0:
        coeffs.pop(0)
    if not coeffs:
        return [mv for mv in range(2, q - 1)]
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
    """Independent direct 4-polynomial multiplication oracle for mixed-degree RHS_w."""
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


def _poly_mul_biv_eps(p, q_poly, mod_q):
    """Multiply two polynomials in F_q[x, y, eps2, eps3] / (eps2^2, eps3^2)."""
    res = {}
    for (x1, y1), a in p.items():
        for (x2, y2), b in q_poly.items():
            key = (x1 + x2, y1 + y2)
            cur = res.get(key)
            if cur is None:
                cur = [0, 0, 0, 0]
                res[key] = cur
            cur[0] = (cur[0] + a[0] * b[0]) % mod_q
            cur[1] = (cur[1] + a[0] * b[1] + a[1] * b[0]) % mod_q
            cur[2] = (cur[2] + a[0] * b[2] + a[2] * b[0]) % mod_q
            cur[3] = (cur[3] + a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0]) % mod_q
    return res


def _binom_power_biv(n, alpha, mod_q):
    if n < 0:
        return {}
    out = {}
    apow = 1
    for s in range(n + 1):
        out[(n - s, s)] = (math.comb(n, s) * apow) % mod_q
        apow = (apow * alpha) % mod_q
    return out


def _add_tagged_poly(target, poly, tag_idx, coeff, mod_q):
    cv = coeff % mod_q
    if cv == 0:
        return
    for key, val in poly.items():
        cur = target.get(key)
        if cur is None:
            cur = [0, 0, 0, 0]
            target[key] = cur
        cur[tag_idx] = (cur[tag_idx] + cv * val) % mod_q


def rhs5_direct_4poly_oracle(a, b, c, d, m, q, v2, v3):
    """Independent direct 4-polynomial multiplication oracle in F_q[x, y, eps2, eps3]/(eps2^2, eps3^2)."""
    p1 = {(5, 0): [1, 0, 0, 0]}
    _add_tagged_poly(p1, {(3, 0): 1}, 1, v2[0], q)
    _add_tagged_poly(p1, {(2, 0): 1}, 2, v3[0], q)

    p2 = {(0, 5): [1, 0, 0, 0]}
    _add_tagged_poly(p2, {(0, 3): 1}, 1, v2[1], q)
    _add_tagged_poly(p2, {(0, 2): 1}, 2, v3[1], q)

    p3 = {}
    _add_tagged_poly(p3, _binom_power_biv(c, 1, q), 0, 1, q)
    _add_tagged_poly(p3, _binom_power_biv(c - 2, 1, q), 1, v2[2], q)
    _add_tagged_poly(p3, _binom_power_biv(c - 3, 1, q), 2, v3[2], q)

    p4 = {}
    _add_tagged_poly(p4, _binom_power_biv(d, m, q), 0, 1, q)
    _add_tagged_poly(p4, _binom_power_biv(d - 2, m, q), 1, v2[3], q)
    _add_tagged_poly(p4, _binom_power_biv(d - 3, m, q), 2, v3[3], q)

    prod = _poly_mul_biv_eps(
        _poly_mul_biv_eps(p1, p2, q),
        _poly_mul_biv_eps(p3, p4, q),
        q,
    )

    out = []
    for t in range(6):
        dx = (a - 1 - 5 + t) + 5
        dy = (b - 1 - t) + 5
        entry = prod.get((dx, dy))
        val = entry[3] if entry is not None else 0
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
            c2 = v2[i2] % q
            if c2 == 0:
                continue
            for i3 in range(4):
                if i2 == i3:
                    continue
                c3 = v3[i3] % q
                if c3 == 0:
                    continue
                ds = [0, 0, 0, 0]
                ds[i2] = 2
                ds[i3] = 3
                kp = eval_k_mod_q(i + ds[0], j + ds[1], c - ds[2], d - ds[3], m, q)
                val = (val + c2 * c3 * kp) % q
        out.append((-val) % q)
    return out


def rhs5_fq_buggy(v2, v3, a, b, c, d, m, q):
    """Reproduces Wave 63 defect allowing i2 == i3."""
    out = []
    for t in range(6):
        i = a - 1 - 5 + t
        j = b - 1 - t
        val = 0
        for i2 in range(4):
            if v2[i2] % q == 0:
                continue
            for i3 in range(4):
                if v3[i3] % q == 0:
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
    """Exact higher-weight verifier (w = 7, 8) using direct 4-polynomial product oracle."""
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
            proj_roots = projective_roots_repaired(bq, cq, q)
            if proj_roots is None:
                return "LIVE_Q_DEG", f"rk=(2,2,{rk3},4,{rk5},{rk6})"
            pts = [[(t1 * u1[j] + t2 * u2[j]) % q for j in range(4)] for t1, t2 in proj_roots]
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

def analyze_h3_factor_z(alpha, beta, c_sz, d_sz, fp, use_gnu_factor=True, use_ecm=True, pinned_primes=None, deadline_ns=None, allow_large_sympy=True):
    all_bad_primes = set()
    unfactored = []

    def add_int_primes(label, n):
        ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=use_ecm, pinned_primes=pinned_primes, deadline_ns=deadline_ns, allow_large_sympy=allow_large_sympy)
        all_bad_primes.update(ps)
        if cof > 1:
            unfactored.append({"label": label, "digits": len(str(cof)), "cofactor": str(cof)})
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
    g_gcd_buggy_digits = 0
    union_strictly_larger_than_gcd = False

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
                    ds[i2] = 2
                    ds[i3] = 3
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
        g_nz = math.gcd(cof4, r5 * g_u3_0) if r5 > 0 else cof4

        # Zero-v3 branch: P0-1 REPAIRED — starts INDEPENDENTLY from cof4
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
            g_union = lcm_support(g_nz, g_z)
            g_gcd_buggy = math.gcd(g_nz, g_z)
            g_nz_digits = len(str(g_nz))
            g_z_digits = len(str(g_z))
            g_union_digits = len(str(g_union))
            g_gcd_buggy_digits = len(str(g_gcd_buggy))
            union_strictly_larger_than_gcd = (g_union > g_gcd_buggy)
            add_int_primes("lcm(g_nz,g_z)", g_union)
        else:
            g_z = cof4
            g_union = lcm_support(g_nz, g_z)
            g_gcd_buggy = math.gcd(g_nz, g_z)
            g_nz_digits = len(str(g_nz))
            g_z_digits = len(str(g_z))
            g_union_digits = len(str(g_union))
            g_gcd_buggy_digits = len(str(g_gcd_buggy))
            union_strictly_larger_than_gcd = (g_union > g_gcd_buggy)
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
        "g_gcd_buggy_digits": g_gcd_buggy_digits,
        "union_strictly_larger_than_gcd": union_strictly_larger_than_gcd,
        "bad_primes": sorted(all_bad_primes),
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


# ---------------------------------------------------------------------------
# Codex P0-1 / P0-2 / P0-3 Regression Verification Suite
# ---------------------------------------------------------------------------

def run_p0_regression_tests():
    # P0-1: Codex toy 143 vs 1
    p0_1_rep = union_branches_repaired(143, [11], [13], 1, 1)
    p0_1_bug = intersect_branches_buggy(143, [11], [13])
    p0_1_ok = (p0_1_rep == 143 and p0_1_bug == 1)

    # P0-2: Codex q=13, bq=1, cq=2 + exhaustive prime scan over q in [5, 7, 11, 13, 17, 19, 23]
    p0_2_pairs = 0
    p0_2_matches = 0
    p0_2_bug_false = 0
    codex_q13 = None
    for q in (5, 7, 11, 13, 17, 19, 23):
        for bq in range(1, q):
            for cq in range(q):
                p0_2_pairs += 1
                rep = projective_roots_repaired(bq, cq, q)
                bug = projective_roots_buggy(bq, cq, q)
                brute = sorted([(1, 0)] + [(x, 1) for x in range(q) if eval_q_homog(x, 1, bq, cq, q) == 0])
                if sorted(rep) == brute:
                    p0_2_matches += 1
                if eval_q_homog(bug[1][0], bug[1][1], bq, cq, q) != 0:
                    p0_2_bug_false += 1
                if q == 13 and bq == 1 and cq == 2:
                    codex_q13 = {
                        "q": q,
                        "bq": bq,
                        "cq": cq,
                        "repaired_roots": [list(p) for p in rep],
                        "repaired_eval_mod_q": [eval_q_homog(p[0], p[1], bq, cq, q) for p in rep],
                        "buggy_finite_root": list(bug[1]),
                        "buggy_eval_mod_q": eval_q_homog(bug[1][0], bug[1][1], bq, cq, q),
                        "passed": (
                            rep == [(1, 0), (11, 1)]
                            and eval_q_homog(11, 1, 1, 2, 13) == 0
                            and list(bug[1]) == [1, 11]
                            and eval_q_homog(1, 11, 1, 2, 13) == 6
                        ),
                    }
    p0_2_ok = (p0_2_matches == p0_2_pairs and codex_q13 is not None and codex_q13["passed"])

    # P0-3: Codex (6,11,10,5), m=2, q=101, v2=v3=(1,0,0,0) + direct 4-poly oracle checks
    cm_rep = rhs5_fq([1, 0, 0, 0], [1, 0, 0, 0], 6, 11, 10, 5, 2, 101)
    cm_ora = rhs5_direct_4poly_oracle(6, 11, 10, 5, 2, 101, (1, 0, 0, 0), (1, 0, 0, 0))
    cm_ora_w = rhs_w_direct_oracle_fq({0: [1, 1, 1, 1], 2: [1, 0, 0, 0], 3: [1, 0, 0, 0]}, 5, 6, 11, 10, 5, 2, 101)
    cm_bug = rhs5_fq_buggy([1, 0, 0, 0], [1, 0, 0, 0], 6, 11, 10, 5, 2, 101)
    cm_ok = (
        cm_rep == [0, 0, 0, 0, 0, 0]
        and cm_ora == [0, 0, 0, 0, 0, 0]
        and cm_ora_w == [0, 0, 0, 0, 0, 0]
        and cm_bug == [96, 45, 55, 58, 95, 31]
    )

    rng = random.Random(10305)
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 61, 101]
    rand_n = 100
    rand_ok = 0
    for _ in range(rand_n):
        rc = rng.randint(2, 12)
        rd = rng.randint(2, 12)
        total = rc + rd + 2
        ra = rng.randint(4, max(4, total - 4))
        rb = total - ra
        rq = rng.choice(primes)
        rm = rng.randint(1, rq - 1)
        rv2 = [rng.randint(0, rq - 1) for _ in range(4)]
        rv3 = [rng.randint(0, rq - 1) for _ in range(4)]
        if rhs5_fq(rv2, rv3, ra, rb, rc, rd, rm, rq) == rhs5_direct_4poly_oracle(ra, rb, rc, rd, rm, rq, rv2, rv3):
            rand_ok += 1

    # Cross-check RHS4/5/6 vs direct oracle on 3 tuples
    v2_t = [3, 5, 7, 11]
    v3_t = [2, 13, 17, 19]
    v4_t = [23, 29, 31, 37]
    h_t = {0: [1, 1, 1, 1], 2: v2_t, 3: v3_t, 4: v4_t}
    cross_ok = True
    for (a, b, c, d, m, q) in [(6, 11, 10, 5, 2, 101), (8, 11, 10, 7, 9, 17), (11, 11, 10, 10, 3, 13)]:
        if rhs4_fq(v2_t, a, b, c, d, m, q) != rhs_w_direct_oracle_fq(h_t, 4, a, b, c, d, m, q):
            cross_ok = False
        if rhs5_fq(v2_t, v3_t, a, b, c, d, m, q) != rhs_w_direct_oracle_fq(h_t, 5, a, b, c, d, m, q):
            cross_ok = False
        if rhs6_fq(v2_t, v3_t, v4_t, a, b, c, d, m, q) != rhs_w_direct_oracle_fq(h_t, 6, a, b, c, d, m, q):
            cross_ok = False

    p0_3_ok = cm_ok and (rand_ok == rand_n) and cross_ok

    require(p0_1_ok, "P0-1 Codex toy regression failed")
    require(p0_2_ok, "P0-2 Codex projective root regression failed")
    require(p0_3_ok, "P0-3 Codex countermodel / oracle regression failed")

    return {
        "all_passed": p0_1_ok and p0_2_ok and p0_3_ok,
        "p0_1_codex_toy": {
            "cof4": 143,
            "nonzero_constraint": [11],
            "zero_constraint": [13],
            "repaired_union_lcm": p0_1_rep,
            "buggy_intersection_gcd": p0_1_bug,
            "passed": p0_1_ok,
        },
        "p0_2_codex_projective": {
            "codex_q13_check": codex_q13,
            "primes_scanned": [5, 7, 11, 13, 17, 19, 23],
            "total_pairs": p0_2_pairs,
            "repaired_exact_matches": p0_2_matches,
            "buggy_false_roots_detected": p0_2_bug_false,
            "passed": p0_2_ok,
        },
        "p0_3_codex_countermodel": {
            "params": {"a": 6, "b": 11, "c": 10, "d": 5, "m": 2, "q": 101, "v2": [1, 0, 0, 0], "v3": [1, 0, 0, 0]},
            "repaired_rhs5": cm_rep,
            "direct_4poly_oracle": cm_ora,
            "buggy_rhs5": cm_bug,
            "countermodel_passed": cm_ok,
            "random_oracle_matches": rand_ok,
            "random_oracle_total": rand_n,
            "rhs4_5_6_cross_check_passed": cross_ok,
            "passed": p0_3_ok,
        },
    }


def self_ast_audit():
    path = os.path.abspath(__file__)
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    n_fl = 0
    n_assert = 0
    n_div = 0
    n_bare_except = 0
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
        elif isinstance(node, ast.ExceptHandler) and node.type is None:
            n_bare_except += 1
    tmp_tok = "/t" + "mp/"
    wdir_tok = "/working" + "_dir/"
    n_hardcoded_tmp = src.count(tmp_tok)
    n_hardcoded_wdir = src.count(wdir_tok)
    return {
        "float_nodes": n_fl,
        "assert_nodes": n_assert,
        "true_div_nodes": n_div,
        "bare_except_nodes": n_bare_except,
        "hardcoded_tmp_occurrences": n_hardcoded_tmp,
        "hardcoded_working_dir_occurrences": n_hardcoded_wdir,
        "clean": (
            n_fl == 0
            and n_assert == 0
            and n_div == 0
            and n_bare_except == 0
            and n_hardcoded_tmp == 0
            and n_hardcoded_wdir == 0
        ),
    }


def parse_and_validate_selection(args, total_rows=48):
    modes = int(bool(args.all)) + int(args.indices is not None) + int(args.range is not None)
    if modes > 1:
        raise ValueError(
            "multiple selection flags provided (--all, --indices, --range are mutually exclusive)"
        )

    if args.indices is not None:
        raw = args.indices.strip()
        if not raw:
            raise ValueError("empty --indices selection (0 rows)")
        parts = raw.split(",")
        sel = []
        seen = set()
        for part in parts:
            tok = part.strip()
            if not tok:
                raise ValueError(f"empty token in --indices {args.indices!r}")
            try:
                val = int(tok, 10)
            except ValueError as exc:
                raise ValueError(f"non-integer token {tok!r} in --indices") from exc
            if val < 1 or val > total_rows:
                raise ValueError(f"index {val} out of range [1, {total_rows}]")
            if val in seen:
                raise ValueError(f"duplicate index {val} in --indices")
            seen.add(val)
            sel.append(val)
        if not sel:
            raise ValueError("empty --indices selection (0 rows)")
        mode = "full_48" if sel == list(range(1, total_rows + 1)) else "partial"
        return sel, mode

    if args.range is not None:
        start_idx, end_idx = args.range
        if start_idx > end_idx:
            raise ValueError(f"reversed range [{start_idx}, {end_idx}]")
        if start_idx < 1 or end_idx > total_rows:
            raise ValueError(f"range [{start_idx}, {end_idx}] out of bounds [1, {total_rows}]")
        sel = list(range(start_idx, end_idx + 1))
        if not sel:
            raise ValueError(f"empty range [{start_idx}, {end_idx}] (0 rows)")
        mode = "full_48" if sel == list(range(1, total_rows + 1)) else "partial"
        return sel, mode

    sel = list(range(1, total_rows + 1))
    if not sel:
        raise ValueError("empty default selection (0 rows)")
    return sel, "full_48"


def _strip_err_prefix(prefix, msg):
    tag = f"{prefix}: "
    while msg.startswith(tag):
        msg = msg[len(tag):]
    return msg


def main():
    parser = argparse.ArgumentParser(
        description="Portable repaired all-48 beta11 H3 audit engine (P0-1/P0-2/P0-3)."
    )
    parser.add_argument("--all", action="store_true", help="Run all 48 original beta11 H3 rows (default).")
    parser.add_argument("--indices", type=str, default=None, help="Comma-separated 1-based row indices.")
    parser.add_argument("--range", nargs=2, type=int, metavar=("START", "END"), default=None,
                        help="Inclusive 1-based row index range.")
    parser.add_argument("--out", type=str, default=None, help="Optional output path for JSON ledger.")
    parser.add_argument("--pinned-support", type=str, default=None,
                        help="Optional path to verified pinned prime-support JSON.")
    parser.add_argument("--no-external-factor", action="store_true",
                        help="Disable external factor/ecm subprocesses and large sympy.factorint.")
    parser.add_argument("--max-factor-sec", type=str, default=None,
                        help="Optional factoring time budget in seconds (decimal string).")
    args = parser.parse_args()

    try:
        max_factor_ms = parse_max_factor_ms(args.max_factor_sec)
    except ValueError as exc:
        print(json.dumps({"status": "FAIL_CLOSED", "error": str(exc)}), file=sys.stderr)
        return 1

    global_pinned_primes = None
    per_row_pinned_primes = {}
    if args.pinned_support is not None:
        try:
            global_pinned_primes, per_row_pinned_primes = load_and_verify_pinned_support(args.pinned_support)
        except ValueError as exc:
            clean_msg = _strip_err_prefix(ERR_PINNED_SUPPORT_INVALID, str(exc))
            formatted_msg = f"{ERR_PINNED_SUPPORT_INVALID}: {clean_msg}"
            err_payload = {
                "status": "FAIL_CLOSED",
                "error_code": ERR_PINNED_SUPPORT_INVALID,
                "message": formatted_msg,
                "pinned_support_path": args.pinned_support,
            }
            print(formatted_msg, file=sys.stderr)
            print(json.dumps(err_payload, indent=2))
            return 1

    use_ext_factor = not bool(args.no_external_factor)
    deadline_ns = None
    if max_factor_ms is not None:
        deadline_ns = time.monotonic_ns() + (max_factor_ms * 1000000)

    try:
        sel_idxs, selection_mode = parse_and_validate_selection(args, total_rows=48)
    except ValueError as exc:
        formatted_msg = f"{ERR_INVALID_SELECTION}: {_strip_err_prefix(ERR_INVALID_SELECTION, str(exc))}"
        err_payload = {
            "status": "FAIL_CLOSED",
            "error_code": ERR_INVALID_SELECTION,
            "message": formatted_msg,
        }
        print(formatted_msg, file=sys.stderr)
        print(json.dumps(err_payload, indent=2))
        return 1

    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p0_results = run_p0_regression_tests()
        h3_outside_k0 = enumerate_h3_outside_k0()
        if len(h3_outside_k0) != 48:
            formatted_msg = f"{ERR_INVALID_SELECTION}: canonical H3 row count {len(h3_outside_k0)} != 48"
            err_payload = {
                "status": "FAIL_CLOSED",
                "error_code": ERR_INVALID_SELECTION,
                "message": formatted_msg,
            }
            print(formatted_msg, file=sys.stderr)
            print(json.dumps(err_payload, indent=2))
            return 1

        rows = []
        w6_surv_all = []
        status_hist_total = Counter()
        total_tested = 0
        total_live = 0
        total_unfac = 0
        closed_count = 0
        open_count = 0
        union_gt_gcd_count = 0

        for idx in sel_idxs:
            tup, fp, exp = h3_outside_k0[idx - 1]
            row_pinned = per_row_pinned_primes.get(idx, global_pinned_primes)
            res = analyze_h3_factor_z(
                *tup,
                fp,
                use_gnu_factor=use_ext_factor,
                use_ecm=use_ext_factor,
                pinned_primes=row_pinned,
                deadline_ns=deadline_ns,
                allow_large_sympy=use_ext_factor,
            )
            row_hist = Counter()
            for _, _, st, _ in res["tested"]:
                row_hist[st] += 1
                status_hist_total[st] += 1

            live_details = []
            w7_w8_verifs = []
            n_w6_q11 = 0
            for q, rv, st, det in res["live"]:
                live_details.append({"q": q, "m": rv, "status": st, "detail": det})
                if st == "LIVE_W6_SURV" and q >= 11:
                    n_w6_q11 += 1
                    w78_st, w78_det = check_w7_w8_fq(*tup, rv, q)
                    ver = {
                        "row_index": idx,
                        "tuple": list(tup),
                        "deg": int(fp.degree()),
                        "q": q,
                        "m": rv,
                        "w6_status": st,
                        "w6_detail": det,
                        "w7_w8_status": w78_st,
                        "w7_w8_detail": w78_det,
                    }
                    w7_w8_verifs.append(ver)
                    w6_surv_all.append(ver)

            unfac_cnt = len(res["unfactored"])
            live_cnt = len(res["live"])
            tested_cnt = len(res["tested"])
            total_tested += tested_cnt
            total_live += live_cnt
            total_unfac += unfac_cnt
            if res["union_strictly_larger_than_gcd"]:
                union_gt_gcd_count += 1

            if unfac_cnt == 0 and live_cnt == 0:
                classification = "CLOSED_BY_ALL_MINORS"
                reason = "0 unfactored cofactors and 0 surviving (q, m) branches mod all exception primes"
                closed_count += 1
            else:
                classification = "SURVIVING_BRANCH_OPEN"
                parts = []
                if live_cnt > 0:
                    parts.append(f"{live_cnt} surviving (q, m) branch(es)")
                if unfac_cnt > 0:
                    parts.append(f"{unfac_cnt} unfactored cofactor(s)")
                reason = " and ".join(parts)
                open_count += 1

            rows.append({
                "row_index": idx,
                "tuple": list(tup),
                "alpha": tup[0],
                "beta": tup[1],
                "c": tup[2],
                "d": tup[3],
                "fp_expr": str(fp.as_expr()),
                "deg": int(fp.degree()),
                "exp": int(exp),
                "nc4": int(res["nc4"]),
                "used_w5": bool(res["used_w5"]),
                "used_w6": bool(res["used_w6"]),
                "r4_digits": int(res["r4_digits"]),
                "cof4_digits": int(res["cof4_digits"]),
                "g_nz_digits": int(res["g_nz_digits"]),
                "g_z_digits": int(res["g_z_digits"]),
                "g_union_digits": int(res["g_union_digits"]),
                "g_gcd_buggy_digits": int(res["g_gcd_buggy_digits"]),
                "union_strictly_larger_than_gcd": bool(res["union_strictly_larger_than_gcd"]),
                "bad_prime_count": int(res["bad_prime_count"]),
                "max_bad_prime": int(res["max_bad_prime"]),
                "bad_primes": res["bad_primes"],
                "unfactored_count": unfac_cnt,
                "unfactored": res["unfactored"],
                "roots_tested": tested_cnt,
                "live_count": live_cnt,
                "live_w6_surv_q_ge_11": n_w6_q11,
                "status_hist": dict(sorted(row_hist.items())),
                "live_branches": live_details,
                "w7_w8_verifications": w7_w8_verifs,
                "classification": classification,
                "classification_reason": reason,
            })

            print(
                f"  {idx:2d}. {str(tup):16s} deg={fp.degree():2d} nc4={res['nc4']} "
                f"W5={int(res['used_w5'])},W6={int(res['used_w6'])} "
                f"| R4={res['r4_digits']:4d}d cof4={res['cof4_digits']:3d}d "
                f"g_u={res['g_union_digits']:2d}d | bad_p={res['bad_prime_count']:2d} "
                f"| unfac={unfac_cnt} tested={tested_cnt:2d} live={live_cnt} "
                f"| {classification}"
            )
            sys.stdout.flush()

    ast_audit = self_ast_audit()
    ledger = {
        "track": "Wave 105 Track 5 - Issue #4 H3 Fail-Closed All-48 Engine v3",
        "selection_mode": selection_mode,
        "guardrail": "Erdos Problem #203 remains OPEN. Local F_q^2 results do NOT solve global #203.",
        "python_version": sys.version,
        "optimize_flag": sys.flags.optimize,
        "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
        "warning_count": len(caught_warnings),
        "ast_audit": ast_audit,
        "p0_regressions": p0_results,
        "summary": {
            "total_h3_outside_k0": len(h3_outside_k0),
            "rows_evaluated": len(rows),
            "closed_by_all_minors": closed_count,
            "surviving_branch_open": open_count,
            "total_unfactored_cofactors": total_unfac,
            "total_roots_tested": total_tested,
            "total_live_branches": total_live,
            "live_w6_surv_q_ge_11_count": len(w6_surv_all),
            "union_strictly_larger_than_gcd_rows": union_gt_gcd_count,
            "status_hist": dict(sorted(status_hist_total.items())),
        },
        "w7_w8_verifications": w6_surv_all,
        "rows": rows,
    }

    if args.out:
        out_dir = os.path.dirname(os.path.abspath(args.out))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(ledger, fh, indent=2)
        print(f"WROTE JSON LEDGER: {args.out}")

    nonprime_bad = []
    for rr in rows:
        for q in rr["bad_primes"]:
            if not sp.isprime(int(q)):
                nonprime_bad.append({"row_index": rr["row_index"], "value": q})

    fail_closed_err = None
    if total_unfac > 0 or nonprime_bad:
        fail_closed_err = ERR_UNFACTORED_COFACTOR
        ledger["status"] = "FAIL_CLOSED"
        ledger["error_code"] = fail_closed_err
        ledger["nonprime_bad_primes"] = nonprime_bad
        if args.out:
            with open(args.out, "w", encoding="utf-8") as fh:
                json.dump(ledger, fh, indent=2)
        print(
            f"{fail_closed_err}: total_unfactored_cofactors={total_unfac}, "
            f"nonprime_bad_primes={len(nonprime_bad)}",
            file=sys.stderr,
        )
    else:
        ledger["status"] = "PASS"
        ledger["error_code"] = None
        if args.out:
            with open(args.out, "w", encoding="utf-8") as fh:
                json.dump(ledger, fh, indent=2)

    print(json.dumps({
        "status": ledger["status"],
        "error_code": ledger["error_code"],
        "selection_mode": selection_mode,
        "rows_evaluated": len(rows),
        "closed_by_all_minors": closed_count,
        "surviving_branch_open": open_count,
        "total_unfactored_cofactors": total_unfac,
        "nonprime_bad_primes_count": len(nonprime_bad),
        "total_roots_tested": total_tested,
        "total_live_branches": total_live,
        "live_w6_surv_q_ge_11_count": len(w6_surv_all),
        "union_strictly_larger_than_gcd_rows": union_gt_gcd_count,
        "pinned_support_used": bool(args.pinned_support is not None),
        "no_external_factor": bool(args.no_external_factor),
        "p0_all_passed": p0_results["all_passed"],
        "ast_clean": ast_audit["clean"],
        "optimize_flag": sys.flags.optimize,
        "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
        "warning_count": len(caught_warnings),
    }, indent=2))
    all_ok = (
        fail_closed_err is None
        and total_unfac == 0
        and len(nonprime_bad) == 0
        and p0_results["all_passed"]
        and ast_audit["clean"]
        and len(caught_warnings) == 0
    )
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
