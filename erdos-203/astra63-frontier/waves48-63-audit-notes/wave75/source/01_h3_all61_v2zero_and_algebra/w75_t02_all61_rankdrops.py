import os
#!/usr/bin/env python3
"""Wave 75 Track 2: All-61 H3 Shapes Multi-Weight Rank-Drop & Simultaneous-Minor Census.

Zero-float exact integer / ZZ[m] / F_q[m] audit across all 61 canonical H3 shapes
(a, 11, c, d), a in 3..11, d in 2..(a+9)//2, c = a+9-d, and all active matrices
M_1, M_2, M_3, M_4, M_5, M_6.

Conventions:
- Uses the exact active-row (ub >= 0 and vb >= 0) and active-column (k <= sz)
  restriction matching the ordinary-polynomial remainder system in Wave 67.
- Cross-checks both the W65 reciprocal-moment matrix (build_mk_dict) and notes
  where the exact W67 remainder matrix agrees (always identical up to column
  signs when K_0(m) = 0).
"""

import argparse
import hashlib
import importlib.util
import json
import math
import runpy
import sys
import time
from itertools import combinations
from pathlib import Path

import sympy as sp

W65_SHA256 = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"
W67_SHA256 = "1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7"

# The 17 primes discovered by Wave 74 check_h3_det_content.py (M_3, d=2 shapes)
W74_17_PRIMES = {
    181, 293, 367, 373, 433, 2003, 6091, 35837, 37463,
    1195589, 1239671, 38196877, 57868309, 41716192873,
    82632163189, 1196567673209, 1513104651217,
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_mk_exact(mod, a, b, c, d, k, w67_mode=False):
    """Build exact active M_k matrix (nrows x ncols) over ZZ[m] (as dicts).

    If w67_mode=True, zeroes out terms with ub+k < a or vb+k < b and negates
    columns A, B to match check_large_q_remainders.get_M identically for all m.
    """
    active_cols = [j for j, sz in enumerate((a, b, c, d)) if k <= sz]
    rows = []
    for t in range(k + 1):
        ub = a - 1 - k + t
        vb = b - 1 - t
        if ub < 0 or vb < 0:
            continue
        if w67_mode:
            e0 = mod.p_sub_d({}, mod.k_dict(ub + k, vb, c, d)) if ub + k >= a else {}
            e1 = mod.p_sub_d({}, mod.k_dict(ub, vb + k, c, d)) if vb + k >= b else {}
            e2 = mod.k_dict(ub, vb, c - k, d)
            e3 = mod.k_dict(ub, vb, c, d - k)
            full = [e0, e1, e2, e3]
        else:
            full = [
                mod.k_dict(ub + k, vb, c, d),
                mod.k_dict(ub, vb + k, c, d),
                mod.k_dict(ub, vb, c - k, d),
                mod.k_dict(ub, vb, c, d - k),
            ]
        rows.append([full[j] for j in active_cols])
    return rows, active_cols


def maximal_minors_z(mod, M):
    nrows = len(M)
    ncols = len(M[0]) if M else 0
    r = min(nrows, ncols)
    if r == 0:
        return [], (nrows, ncols, 0)
    minors = []
    if nrows >= ncols:
        for ridx in combinations(range(nrows), ncols):
            sub = [M[i] for i in ridx]
            p = mod.dict_to_poly_z(mod.det_dict(sub))
            minors.append(p)
    else:
        for cidx in combinations(range(ncols), nrows):
            sub = [[M[i][j] for j in cidx] for i in range(nrows)]
            p = mod.dict_to_poly_z(mod.det_dict(sub))
            minors.append(p)
    return minors, (nrows, ncols, r)


def frob_roots_poly(M_SYM, gg, q):
    """Exact F_q-rational roots polynomial gcd(gg, m^q - m) mod q."""
    if gg.degree() == 0:
        return gg
    x = sp.Poly(M_SYM, M_SYM, modulus=q)
    z = sp.Poly(1, M_SYM, modulus=q)
    power = x.rem(gg)
    ee = q
    while ee:
        if ee % 2:
            z = (z * power).rem(gg)
        power = (power * power).rem(gg)
        ee //= 2
    return sp.gcd(gg, z - x)


def strip_factor(poly, fac):
    """Repeatedly divide poly by fac while divisible."""
    while not poly.is_zero and poly.degree() > 0:
        c = sp.gcd(poly, fac)
        if c.degree() == 0:
            break
        poly = poly.exquo(c)
    return poly


def extract_fq_roots(M_SYM, gg, q):
    """Return sorted list of roots in F_q of a squarefree product of linear factors."""
    if gg.is_zero or gg.degree() == 0:
        return []
    facs = sp.factor_list(gg, modulus=q)[1]
    roots = []
    for f, _ in facs:
        if f.degree() == 1:
            lc = int(f.LC()) % q
            ct = int(f.eval(0)) % q
            r = (-ct * pow(lc, -1, q)) % q
            roots.append(r)
    return sorted(set(roots))


def analyze_matrix(mod, tup, k, all170, w67_mode=False, check_all_primes=False):
    a, b, c, d = tup
    M, act = build_mk_exact(mod, a, b, c, d, k, w67_mode=w67_mode)
    minors, (nrows, ncols, r) = maximal_minors_z(mod, M)
    nonzero = [p for p in minors if not p.is_zero]
    if not nonzero:
        return {
            "tup": tup, "k": k, "dims": (nrows, ncols), "active": act,
            "identically_zero": True,
        }
    cont = math.gcd(*(abs(int(p.content())) for p in nonzero))
    content_primes = set(map(int, sp.factorint(cont))) if cont > 1 else set()

    # Divide out integer content and compute primitive ZZ[m] gcd
    prim_minors = [p.exquo(sp.Poly(cont, mod.M_SYM, domain=sp.ZZ)) for p in nonzero]
    g = prim_minors[0]
    for p in prim_minors[1:]:
        g = sp.gcd(g, p, domain=sp.ZZ)
        _, g = g.primitive()
        g = sp.Poly(g.as_expr(), mod.M_SYM, domain=sp.ZZ)
        if g.degree() == 0:
            break
    # Strip trivial m, m-1, m+1 from g for reporting
    bad_z = sp.Poly(mod.M_SYM * (mod.M_SYM - 1) * (mod.M_SYM + 1), mod.M_SYM, domain=sp.ZZ)
    g_nontriv = strip_factor(g, bad_z) if g.degree() > 0 else g

    resids = []
    for p in prim_minors:
        q_poly = p.exquo(g) if g.degree() > 0 else p
        if q_poly.domain != sp.ZZ:
            _, q_poly = q_poly.primitive()
            q_poly = sp.Poly(q_poly.as_expr(), mod.M_SYM, domain=sp.ZZ)
        resids.append(q_poly)
    extras = set()
    no_finite_res = False
    if len(resids) > 1 and not any(x.degree() == 0 and abs(int(x.LC())) == 1 for x in resids):
        rr = []
        for x, y in combinations(resids, 2):
            v = abs(int(sp.resultant(x, y, mod.M_SYM, domain=sp.ZZ)))
            if v:
                rr.append(v)
        if rr:
            R_gcd = math.gcd(*rr)
            if R_gcd > 1:
                extras = set(map(int, sp.factorint(R_gcd)))
        else:
            no_finite_res = True

    suspects = content_primes | extras
    outside170 = sorted(suspects - all170)
    target_primes = sorted(suspects) if check_all_primes else outside170

    k0_z = mod.dict_to_poly_z(mod.k_dict(a - 1, b - 1, c, d))
    root_findings = []
    for q in target_primes:
        ff = lambda p: sp.Poly(p.as_expr(), mod.M_SYM, modulus=q)
        gg = ff(nonzero[0])
        for p in nonzero[1:]:
            gg = sp.gcd(gg, ff(p))
            if gg.degree() == 0 and not gg.is_zero:
                break
        if gg.is_zero:
            root_findings.append({
                "q": q, "all_m": True, "roots": [], "k0_roots": [],
                "minus1_root": True, "in_w74_17": q in W74_17_PRIMES,
            })
            continue
        # Exclude m=0, m=1; track m=-1 separately
        bad01 = sp.Poly(mod.M_SYM * (mod.M_SYM - 1), mod.M_SYM, modulus=q)
        gg_01 = strip_factor(gg, bad01)
        has_m1 = (gg_01.eval(q - 1) % q == 0) if gg_01.degree() > 0 else False
        bad_m1 = sp.Poly(mod.M_SYM + 1, mod.M_SYM, modulus=q)
        gg_adm = strip_factor(gg_01, bad_m1)
        if gg_adm.degree() > 0:
            gg_frob = frob_roots_poly(mod.M_SYM, gg_adm, q)
        else:
            gg_frob = gg_adm
        if gg_frob.degree() > 0 or has_m1:
            roots = extract_fq_roots(mod.M_SYM, gg_frob, q) if gg_frob.degree() > 0 else []
            k0_q = ff(k0_z)
            k0_roots = [r for r in roots if k0_q.eval(r) % q == 0]
            root_findings.append({
                "q": q, "all_m": False, "roots": roots, "k0_roots": k0_roots,
                "minus1_root": has_m1, "in_w74_17": q in W74_17_PRIMES,
            })

    return {
        "tup": tup, "k": k, "dims": (nrows, ncols), "active": act,
        "identically_zero": False,
        "n_minors": len(minors), "n_nonzero": len(nonzero),
        "content": cont, "content_primes": sorted(content_primes),
        "poly_gcd": str(g.as_expr()) if g.degree() > 0 else "1",
        "poly_gcd_nontriv": str(g_nontriv.as_expr()) if g_nontriv.degree() > 0 else "1",
        "pairres_suspects": sorted(extras),
        "no_finite_res": no_finite_res,
        "outside170": outside170,
        "findings": root_findings,
    }


def main():
    t0 = time.time()
    repo_base = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w75")).joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    p = argparse.ArgumentParser()
    p.add_argument("--generator", type=Path, default=repo_base.joinpath("wave65/review/derived-h3/certify_beta11_h3_all_minors.py"))
    p.add_argument("--ledger", type=Path, default=repo_base.joinpath("wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl"))
    p.add_argument("--w67", type=Path, default=repo_base.joinpath("wave67/review/derived-h3/check_large_q_remainders.py"))
    p.add_argument("--weights", type=str, default="1,2,3,4,5,6")
    p.add_argument("--w67-mode", action="store_true", help="Use exact W67 remainder matrix convention (zero ub+k<a, vb+k<b)")
    args = p.parse_args()

    if sha256_file(args.generator) != W65_SHA256:
        raise ValueError("W65 generator SHA-256 mismatch")
    if sha256_file(args.w67) != W67_SHA256:
        raise ValueError("W67 checker SHA-256 mismatch")

    spec = importlib.util.spec_from_file_location("w65", args.generator)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    rs = [json.loads(l) for l in args.ledger.read_text().splitlines()]
    all170 = {int(q) for row in rs for q in row["roots"]}
    w65_shapes = {tuple(row["tup"]) for row in rs}
    weights = [int(x) for x in args.weights.split(",")]

    all61 = []
    for a in range(3, 12):
        for d in range(2, (a + 9) // 2 + 1):
            all61.append((a, 11, a + 9 - d, d))

    print(f"MODE: {'W67-remainder' if args.w67_mode else 'W65-exact-active'} | shapes={len(all61)} | weights={weights} | old170={len(all170)}")
    print("=" * 90)

    all_findings = []
    new_primes_outside_187 = set()
    w74_primes_seen = set()
    k0_survivors = []
    poly_gcds = []
    all_m_drops = []
    minus1_hits = []
    ident_zero = []

    for k in weights:
        k_new_primes = set()
        k_roots = 0
        k_k0_roots = 0
        for tup in all61:
            res = analyze_matrix(mod, tup, k, all170, w67_mode=args.w67_mode)
            is_non_w65 = tup not in w65_shapes
            if res["identically_zero"]:
                ident_zero.append((k, tup))
                continue
            if res["poly_gcd_nontriv"] != "1":
                poly_gcds.append((k, tup, res["dims"], res["poly_gcd_nontriv"]))
            for fd in res["findings"]:
                q = fd["q"]
                if fd["all_m"]:
                    all_m_drops.append((k, tup, res["dims"], q, is_non_w65))
                    if q not in W74_17_PRIMES:
                        new_primes_outside_187.add(q)
                        k_new_primes.add(q)
                    continue
                if fd["minus1_root"]:
                    minus1_hits.append((k, tup, res["dims"], q, is_non_w65))
                if fd["roots"]:
                    if fd["in_w74_17"]:
                        w74_primes_seen.add(q)
                    else:
                        new_primes_outside_187.add(q)
                        k_new_primes.add(q)
                    k_roots += len(fd["roots"])
                    k_k0_roots += len(fd["k0_roots"])
                    all_findings.append((k, tup, res["dims"], q, fd["roots"], fd["k0_roots"], is_non_w65, fd["in_w74_17"]))
                    for m in fd["k0_roots"]:
                        k0_survivors.append((k, tup, q, m, is_non_w65, fd["in_w74_17"]))
        print(f"SUMMARY M_{k}: roots_outside170={k_roots} | k0_roots={k_k0_roots} | new_primes_outside187={len(k_new_primes)}")

    print("\n" + "=" * 90)
    print(f"IDENTICALLY ZERO MATRICES: {len(ident_zero)}")
    for x in ident_zero:
        print(" ", x)

    print(f"\nNONTRIVIAL POLYNOMIAL COMMON FACTORS (over QQ[m], excl. m, m-1, m+1): {len(poly_gcds)}")
    for k, tup, dims, gstr in poly_gcds:
        print(f"  M_{k} {tup} dims={dims} gcd={gstr}")

    print(f"\nALL-m RANK DROPS (content primes outside 170): {len(all_m_drops)}")
    for k, tup, dims, q, nw in all_m_drops:
        print(f"  M_{k} {tup} dims={dims} q={q} non_w65={nw}")

    print(f"\nMINUS-1 (m=-1 mod q) HITS OUTSIDE 170: {len(minus1_hits)}")
    for k, tup, dims, q, nw in minus1_hits:
        print(f"  M_{k} {tup} dims={dims} q={q} non_w65={nw}")

    print(f"\nADMISSIBLE ROOTS (m != 0, 1, -1) OUTSIDE 170: {len(all_findings)} (shape,k,q) tuples")
    for k, tup, dims, q, roots, k0r, nw, in17 in sorted(all_findings):
        tag = "W74-17" if in17 else "NEW>187"
        print(f"  [{tag}] M_{k} {tup} dims={dims} non_w65={nw} q={q} roots={roots} K0_zero={k0r}")

    print(f"\nDISTINCT W74-17 PRIMES SEEN: {len(w74_primes_seen)} -> {sorted(w74_primes_seen)}")
    print(f"DISTINCT NEW PRIMES OUTSIDE 187: {len(new_primes_outside_187)} -> {sorted(new_primes_outside_187)}")
    print(f"TOTAL K0=0 SURVIVORS (outside 170): {len(k0_survivors)}")

    # Verify K0=0 survivors with pinned W67 ordinary-polynomial remainder verifier
    if k0_survivors:
        print("\n" + "=" * 90)
        print("W67 ORDINARY-POLYNOMIAL REMAINDER VERIFICATION OF K0=0 SURVIVORS:")
        w67_mod = runpy.run_path(str(args.w67))
        seen_tqm = set()
        for k, tup, q, m, nw, in17 in sorted(k0_survivors):
            if (tup, q, m) in seen_tqm:
                continue
            seen_tqm.add((tup, q, m))
            is_prime = sp.isprime(q)
            print(f"  CHECKING M_{k} {tup} q={q} (prime={is_prime}) m={m} non_w65={nw} in_w74_17={in17} -> ", end="", flush=True)
            if not is_prime:
                print("SKIPPED (not prime)")
                continue
            try:
                w67_mod["main"](tup, q, m)
            except Exception as e:
                print(f"W67_EXCEPTION: {type(e).__name__}: {e}")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
