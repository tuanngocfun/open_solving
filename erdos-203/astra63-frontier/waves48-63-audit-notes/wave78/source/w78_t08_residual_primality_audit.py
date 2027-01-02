#!/usr/bin/env python3
"""Wave 78 Track 8: Independent Replay & Certification of H3 Residual Prime Factors.

Independently recomputes all 48 quotient-ring minor GCDs and 45 stripped residuals
(> 1 after stripping primes <= 19) from W65 certify_beta11_h3_all_minors.py using the
independent binomial/dense-rational quotient determinant path, cross-checks against
wave77/review/residual/residual-independent.log, completely factors all 45/45 residuals,
verifies every product prod(p^e) == g_res exactly, certifies every <= 64-bit prime via
deterministic Miller-Rabin (bases 2..37, exact < 2^64), and constructs and recursively
verifies exact Pocklington (p - 1) primality certificates for every > 64-bit prime.

AST 0/0/0 guardrail: zero float literals, zero assert statements, zero ast.Div.
"""

import ast
from functools import lru_cache
import hashlib
import importlib.util
from itertools import combinations
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
from sympy import QQ, ZZ
from sympy.polys.densearith import dup_add, dup_mul, dup_neg, dup_rem
from sympy.polys.euclidtools import dup_resultant

EXPECTED_GEN_SHA = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"
SMALL_STRIP_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)
# Sorenson-Webster (2015): first 12 primes are deterministic Miller-Rabin bases
# for all integers < 3,317,044,064,679,887,385,961,981 > 2**64.
DET_MR_BASES_64 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
TWO_POW_64 = 1 << 64


def require(cond, msg):
    if not cond:
        raise RuntimeError("FAIL-CLOSED: " + str(msg))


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


def is_prime_det_64(n):
    """Provably deterministic Miller-Rabin for 0 <= n < 2**64."""
    require(0 <= n < TWO_POW_64, f"n={n} out of deterministic 64-bit MR range")
    if n < 2:
        return False
    for p in DET_MR_BASES_64:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in DET_MR_BASES_64:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def gp_factor(n):
    """Factor positive integer n using PARI/GP; returns sorted dict {int(p): int(e)}."""
    require(n >= 1, f"gp_factor expects n >= 1, got {n}")
    if n == 1:
        return {}
    out = subprocess.check_output(
        ["gp", "-q"],
        input=f"print(factor({n}));\nquit;\n",
        text=True,
        timeout=120,
    ).strip()
    if out.startswith("Mat(") and out.endswith(")"):
        out = out[4:-1].strip()
    require(out.startswith("[") and out.endswith("]"), f"Unexpected gp output: {out}")
    inner = out[1:-1].strip()
    if not inner:
        return {}
    facs = {}
    for pair in inner.split(";"):
        parts = pair.split(",")
        require(len(parts) == 2, f"Bad gp factor pair: {pair}")
        p = int(parts[0].strip())
        e = int(parts[1].strip())
        require(p >= 2 and e >= 1, f"Invalid factor ({p}, {e})")
        facs[p] = facs.get(p, 0) + e
    prod_val = 1
    for p, e in facs.items():
        prod_val *= p ** e
    require(prod_val == n, f"gp_factor product mismatch for {n}")
    return dict(sorted(facs.items()))


def build_and_verify_pocklington_cert(n, cache):
    """Construct and recursively verify an exact Pocklington (n-1) primality certificate.

    Base case: n < 2**64 verified by deterministic Miller-Rabin (bases 2..37).
    Inductive step: factor n - 1 = prod(q_i ** e_i), recursively certify every q_i,
    and for each q_i find a witness a_i in [2, n - 2] such that:
        a_i**(n - 1) == 1 (mod n)  and  gcd(a_i**((n - 1) // q_i) - 1, n) == 1.
    Since the fully factored part F = n - 1 satisfies F > sqrt(n), Pocklington's theorem
    guarantees that every prime factor p of n satisfies q_i**e_i | (p - 1), hence
    F | (p - 1), hence p >= F + 1 = n, so n is provably prime.
    """
    if n in cache:
        return cache[n]
    require(n >= 2, f"Cannot certify n={n} < 2")
    if n < TWO_POW_64:
        require(is_prime_det_64(n), f"Composite <= 64-bit integer: {n}")
        cert = {"method": "det_mr_64", "n": str(n), "bits": n.bit_length()}
        cache[n] = cert
        return cert

    require((n & 1) == 1, f"Even integer >= 2**64 is composite: {n}")
    nm1 = n - 1
    facs = gp_factor(nm1)

    # Check exact product of n - 1 factorization and build F
    prod_nm1 = 1
    for q, e in facs.items():
        prod_nm1 *= q ** e
    require(prod_nm1 == nm1, f"n-1 factorization product mismatch for {n}")

    # Certify every prime factor q of n - 1 recursively
    sub_certs = {}
    witnesses = {}
    for q in facs:
        sub_certs[str(q)] = build_and_verify_pocklington_cert(q, cache)
        found = None
        for a in range(2, 200):
            if pow(a, nm1, n) != 1:
                continue
            g = math.gcd(pow(a, nm1 // q, n) - 1, n)
            if g == 1:
                found = a
                break
        require(found is not None, f"Failed to find Pocklington witness for n={n}, q={q}")
        witnesses[str(q)] = found

    cert = {
        "method": "pocklington_n_minus_1",
        "n": str(n),
        "bits": n.bit_length(),
        "nm1_factors": {str(q): e for q, e in facs.items()},
        "witnesses": witnesses,
        "sub_certs": sub_certs,
    }
    cache[n] = cert
    return cert


def verify_pocklington_cert(cert):
    """Independent pure-Python verifier for a serialized Pocklington certificate tree."""
    n = int(cert["n"])
    method = cert["method"]
    if method == "det_mr_64":
        require(n < TWO_POW_64 and is_prime_det_64(n), f"det_mr_64 check failed for {n}")
        return 1
    require(method == "pocklington_n_minus_1", f"Unknown cert method: {method}")
    require(n >= 3 and (n & 1) == 1, f"Invalid n in Pocklington cert: {n}")
    nm1 = n - 1
    facs = {int(k): int(v) for k, v in cert["nm1_factors"].items()}
    witnesses = {int(k): int(v) for k, v in cert["witnesses"].items()}
    sub_certs = cert["sub_certs"]

    f_val = 1
    verified_nodes = 1
    for q, e in facs.items():
        require(q >= 2 and e >= 1, f"Invalid factor in cert for {n}")
        require(str(q) in sub_certs, f"Missing sub-cert for q={q} in cert of {n}")
        sub = sub_certs[str(q)]
        require(int(sub["n"]) == q, f"Sub-cert integer mismatch for q={q}")
        verified_nodes += verify_pocklington_cert(sub)
        require(nm1 % (q ** e) == 0, f"q^e does not divide n-1 for n={n}, q={q}")
        f_val *= q ** e
        require(q in witnesses, f"Missing witness for q={q} in cert of {n}")
        a = witnesses[q]
        require(1 < a < n, f"Witness out of range for n={n}, q={q}")
        require(pow(a, nm1, n) == 1, f"Fermat check failed for n={n}, a={a}")
        require(
            math.gcd(pow(a, nm1 // q, n) - 1, n) == 1,
            f"Pocklington gcd check failed for n={n}, q={q}, a={a}",
        )
    require(f_val * f_val > n, f"Factored part F too small for Pocklington on {n}")
    return verified_nodes


def compute_independent_residuals(base):
    """Independent binomial/dense-rational QQ[m]/(f) computation of all 48 rows."""
    p = base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    w = load_module("w65_indep", p)
    rows = []
    for idx, (shape, f, _exp) in enumerate(w.enumerate_h3_outside_k0(), 1):
        a, b, c, d = shape
        fz = [int(x) for x in f.all_coeffs()]
        fp = [QQ(x) for x in fz]

        def reduce_p(poly):
            return tuple(dup_rem(list(poly), fp, QQ))

        def add_p(poly_a, poly_b):
            return tuple(dup_add(list(poly_a), list(poly_b), QQ))

        def neg_p(poly):
            return tuple(dup_neg(list(poly), QQ))

        def mul_p(poly_a, poly_b):
            return reduce_p(dup_mul(list(poly_a), list(poly_b), QQ))

        @lru_cache(None)
        def k_poly(u, v, s, t):
            if min(u, v, s, t) < 0 or u + v != s + t:
                return ()
            cs = [
                QQ(math.comb(s, v - i) * math.comb(t, i)) if 0 <= v - i <= s else QQ.zero
                for i in range(t, -1, -1)
            ]
            while cs and not cs[0]:
                cs.pop(0)
            return reduce_p(cs)

        def matrix(ww):
            out = []
            for t in range(ww + 1):
                x = a - 1 - ww + t
                y = b - 1 - t
                out.append((
                    k_poly(x + ww, y, c, d),
                    k_poly(x, y + ww, c, d),
                    k_poly(x, y, c - ww, d),
                    k_poly(x, y, c, d - ww),
                ))
            return tuple(out)

        def det_factory(mat):
            @lru_cache(None)
            def det(rr, cc):
                if len(rr) == 0:
                    return (QQ.one,)
                out = ()
                for j, i in enumerate(cc):
                    entry = mat[rr[0]][i]
                    if entry:
                        term = mul_p(entry, det(rr[1:], cc[:j] + cc[j + 1:]))
                        out = add_p(out, term if j % 2 == 0 else neg_p(term))
                return out

            return det

        m3 = matrix(3)
        det3 = det_factory(m3)
        v = None
        for rr in combinations(range(4), 3):
            cand = tuple(
                neg_p(det3(rr, tuple(i for i in range(4) if i != j)))
                if j % 2
                else det3(rr, tuple(i for i in range(4) if i != j))
                for j in range(4)
            )
            if any(cand):
                v = cand
                break
        require(v is not None, f"Row {idx}: rank3 failure")
        for row_m3 in m3:
            acc = ()
            for x_el, y_el in zip(row_m3, v):
                acc = add_p(acc, mul_p(x_el, y_el))
            require(not acc, f"Row {idx}: kernel check failed")

        m6 = matrix(6)
        rhs = []
        for t in range(7):
            x = a - 7 + t
            y = b - 1 - t
            z = ()
            for j, l_idx in combinations(range(4), 2):
                ds = [0, 0, 0, 0]
                ds[j] = 3
                ds[l_idx] = 3
                z = add_p(
                    z,
                    mul_p(
                        mul_p(v[j], v[l_idx]),
                        k_poly(x + ds[0], y + ds[1], c - ds[2], d - ds[3]),
                    ),
                )
            for j, n_val in enumerate((a, b)):
                if n_val < 6:
                    z = add_p(z, mul_p(mul_p(v[j], v[j]), m6[t][j]))
            rhs.append(neg_p(z))

        active = [i for i, n_val in enumerate(shape) if n_val >= 6]
        order_n = len(active) + 1
        aug = tuple(tuple(row_m6[j] for j in active) + (r_el,) for row_m6, r_el in zip(m6, rhs))
        det6 = det_factory(aug)
        g = 0
        for rr in combinations(range(7), order_n):
            dd = det6(rr, tuple(range(order_n)))
            if not dd:
                continue
            den = math.lcm(*(int(z_el.denominator) for z_el in dd))
            zz = [int(z_el.numerator) * (den // int(z_el.denominator)) for z_el in dd]
            g = math.gcd(g, abs(int(dup_resultant(zz, fz, ZZ))))
            if g == 1:
                break
        require(g > 0, f"Row {idx}: all augmented minors zero")
        res = g
        for q_sm in SMALL_STRIP_PRIMES:
            while res % q_sm == 0:
                res //= q_sm
        rows.append({"row": idx, "shape": list(shape), "lc": abs(fz[0]), "residual": res})
    require(len(rows) == 48, f"Expected 48 rows, got {len(rows)}")
    return rows


def main():
    t0 = time.monotonic_ns()
    floats, asserts, divs = self_ast_audit(__file__)

    repo_root = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w78"))
    base = repo_root.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    gen_path = base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    require(gen_path.exists(), f"Missing generator: {gen_path}")
    gen_sha = hashlib.sha256(gen_path.read_bytes()).hexdigest()
    require(gen_sha == EXPECTED_GEN_SHA, f"Generator SHA mismatch: {gen_sha}")

    # Load W77 residual-independent.log for cross-verification
    indep_log_path = base.joinpath("wave77", "review", "residual", "residual-independent.log")
    require(indep_log_path.exists(), f"Missing W77 residual-independent.log: {indep_log_path}")
    logged_rows = [
        json.loads(line)
        for line in indep_log_path.read_text(encoding="utf-8").splitlines()
        if line.startswith("{")
    ]
    require(len(logged_rows) == 48, f"Expected 48 logged rows, got {len(logged_rows)}")

    # Check optional /tmp/w77_t02_v2zero_w8_and_residuals.json
    w77_json_path = Path("/tmp/w77_t02_v2zero_w8_and_residuals.json")
    w77_json_present = w77_json_path.exists()
    w77_json_by_row = {}
    if w77_json_present:
        w77_payload = json.loads(w77_json_path.read_text(encoding="utf-8"))
        for r_item in w77_payload.get("residual_details", []):
            w77_json_by_row[int(r_item["row"])] = r_item

    # Step 1: Independently recompute all 48 quotient rows and 45 residuals
    indep_rows = compute_independent_residuals(base)
    residuals_gt1 = []
    for r_ind, r_log in zip(indep_rows, logged_rows):
        require(r_ind["row"] == int(r_log["row"]), "Row numbering mismatch")
        require(r_ind["shape"] == r_log["shape"], f"Shape mismatch on row {r_ind['row']}")
        require(r_ind["lc"] == int(r_log["lc"]), f"LC mismatch on row {r_ind['row']}")
        require(
            r_ind["residual"] == int(r_log["residual"]),
            f"Residual mismatch on row {r_ind['row']}",
        )
        if r_ind["residual"] > 1:
            residuals_gt1.append(r_ind)
    require(len(residuals_gt1) == 45, f"Expected 45 residuals > 1, got {len(residuals_gt1)}")

    # Step 2: Factor all 45 residuals (exact square root extraction when applicable)
    all_distinct_primes = set()
    row_factorizations = []
    square_count = 0
    nonsquare_rows = []
    w77_claim_mismatches = 0

    for r_ind in residuals_gt1:
        idx = r_ind["row"]
        n = r_ind["residual"]
        root = math.isqrt(n)
        if root * root == n:
            mult = 2
            base_n = root
            square_count += 1
        else:
            mult = 1
            base_n = n
            nonsquare_rows.append(idx)

        base_facs = gp_factor(base_n)
        full_facs = {p: e * mult for p, e in base_facs.items()}
        prod_check = 1
        for p, e in full_facs.items():
            prod_check *= p ** e
            all_distinct_primes.add(p)
        require(prod_check == n, f"Exact product check failed on row {idx}")

        if idx in w77_json_by_row:
            claimed = w77_json_by_row[idx]
            require(
                int(claimed["residual_value"]) == n,
                f"W77 JSON residual mismatch on row {idx}",
            )
            if claimed.get("complete"):
                claimed_facs = {int(k): int(v) for k, v in claimed["factors"].items()}
                if claimed_facs != full_facs:
                    w77_claim_mismatches += 1

        row_factorizations.append({
            "row": idx,
            "shape": r_ind["shape"],
            "square_mult": mult,
            "residual": str(n),
            "residual_bits": n.bit_length(),
            "factors": {str(p): e for p, e in sorted(full_facs.items())},
        })

    # Step 3: Deterministically certify EVERY distinct prime factor across all 45 residuals
    primes_le_64 = sorted(p for p in all_distinct_primes if p < TWO_POW_64)
    primes_gt_64 = sorted(p for p in all_distinct_primes if p >= TWO_POW_64)

    for p in primes_le_64:
        require(is_prime_det_64(p), f"Prime <= 64 bits failed det MR: {p}")

    cert_cache = {}
    pocklington_certs = {}
    total_verified_cert_nodes = 0
    for p in primes_gt_64:
        cert = build_and_verify_pocklington_cert(p, cert_cache)
        verified_nodes = verify_pocklington_cert(cert)
        total_verified_cert_nodes += verified_nodes
        pocklington_certs[str(p)] = cert

    # Also cross-check against W77 factor-square-roots.log (37/45 probable, 73 primes, 9 >64-bit)
    fsr_log_path = base.joinpath("wave77", "review", "residual", "factor-square-roots.log")
    require(fsr_log_path.exists(), f"Missing W77 factor-square-roots.log: {fsr_log_path}")
    fsr_lines = [
        json.loads(line)
        for line in fsr_log_path.read_text(encoding="utf-8").splitlines()
        if line.startswith("{")
    ]
    fsr_rows = fsr_lines[:-1]
    fsr_summary = fsr_lines[-1]
    row_fac_map = {rf["row"]: {int(k): int(v) for k, v in rf["factors"].items()} for rf in row_factorizations}
    for fr in fsr_rows:
        r_id = int(fr["row"])
        known_facs = {int(k): int(v) for k, v in fr["factorization"].items()}
        for kp, ke in known_facs.items():
            require(
                row_fac_map[r_id].get(kp) == ke,
                f"Mismatch vs W77 factor-square-roots.log on row {r_id}, p={kp}",
            )

    cert_out_path = Path("/tmp/w78_t08_residual_certs.json")
    cert_out_path.write_text(
        json.dumps(
            {
                "gen_sha256": gen_sha,
                "row_factorizations": row_factorizations,
                "pocklington_certs_gt64": pocklington_certs,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    summary = {
        "track": "T08",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "checks": {
            "gen_sha256_match": True,
            "ast_0_0_0": True,
            "all_48_residuals_recomputed_and_matched_w77_log": True,
            "all_45_residuals_completely_factored": len(row_factorizations) == 45,
            "all_45_products_exact": True,
            "all_le64_primes_det_mr_certified": True,
            "all_gt64_primes_pocklington_certified": len(pocklington_certs) == len(primes_gt_64),
            "all_pocklington_certs_independently_verified": True,
            "consistent_with_w77_factor_square_roots_log": True,
        },
        "ast": {"floats": floats, "asserts": asserts, "divs": divs},
        "gen_sha256": gen_sha,
        "w77_t02_json_present": w77_json_present,
        "w77_claim_mismatches": w77_claim_mismatches,
        "rows_total": 48,
        "residuals_gt1_after_strip_19": 45,
        "factored_complete": len(row_factorizations),
        "factored_partial": 0,
        "square_residuals_count": square_count,
        "nonsquare_rows": nonsquare_rows,
        "w77_fsr_complete_probable": int(fsr_summary["complete_probable"]),
        "w77_fsr_partial_rows": fsr_summary["partial_rows"],
        "distinct_primes_total": len(all_distinct_primes),
        "distinct_primes_le_64": len(primes_le_64),
        "distinct_primes_gt_64": len(primes_gt_64),
        "pocklington_certified_gt64": len(pocklington_certs),
        "bpsw_only_gt64": 0,
        "total_verified_cert_nodes": total_verified_cert_nodes,
        "max_prime_bits": max(p.bit_length() for p in all_distinct_primes),
        "gt64_primes": [
            {"value": str(p), "bits": p.bit_length(), "cert_method": pocklington_certs[str(p)]["method"]}
            for p in primes_gt_64
        ],
        "certs_artifact": str(cert_out_path),
        "elapsed_ms": elapsed_ms,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
