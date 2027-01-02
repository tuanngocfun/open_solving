"""Wave 81 Track 1: Exact All-Prime W4 Resultant Closure on 56/63 Inconsistent Rank-3 Strata."""
import ast
import json
import math
import os
import sys
import warnings
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path

warnings.filterwarnings("ignore")

from sympy import GF, QQ, ZZ, Poly, Symbol, factor_list, factorint, gcdex, lcm, resultant
from sympy.polys.galoistools import gf_gcd, gf_pow_mod, gf_sub

m = Symbol("m")


def fail(msg):
    out = {
        "track": "T01",
        "status": "FAIL",
        "skipped": [],
        "errors": [msg],
    }
    print(json.dumps(out))
    sys.exit(1)


def check_ast_0_0_0(path):
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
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
    return floats == 0 and asserts == 0 and divs == 0, {
        "floats": floats,
        "asserts": asserts,
        "divs": divs,
    }


@lru_cache(None)
def K_zz(u, v, c, d):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return Poly(0, m, domain=ZZ)
    expr = 0
    for j in range(d + 1):
        if 0 <= v - j <= c:
            expr = expr + math.comb(c, v - j) * math.comb(d, j) * (m ** j)
    return Poly(expr, m, domain=ZZ)


def coeff_zz(sh, w, t, ds):
    a, b, c, d = sh
    return K_zz(a - 1 - w + t + ds[0], b - 1 - t + ds[1], c - ds[2], d - ds[3])


def mat_zz(sh, w):
    return [
        [coeff_zz(sh, w, t, [w * (i == j) for i in range(4)]) for j in range(4)]
        for t in range(w + 1)
    ]


def rank_qf(A_qq, f_qq):
    A = [[a.rem(f_qq) for a in row] for row in A_qq]
    r = 0
    for j in range(len(A[0])):
        i = next((idx for idx in range(r, len(A)) if not A[idx][j].is_zero), None)
        if i is None:
            continue
        A[r], A[i] = A[i], A[r]
        inv = A[r][j].invert(f_qq)
        A[r] = [(x * inv).rem(f_qq) for x in A[r]]
        for idx in range(r + 1, len(A)):
            z = A[idx][j]
            if not z.is_zero:
                A[idx] = [(x - z * y).rem(f_qq) for x, y in zip(A[idx], A[r])]
        r += 1
        if r == len(A):
            break
    return r


def det_poly_zz(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    total = Poly(0, m, domain=ZZ)
    for col in range(n):
        entry = M[0][col]
        if entry.is_zero:
            continue
        sub = [row[:col] + row[col + 1 :] for row in M[1:]]
        term = entry * det_poly_zz(sub)
        total = (total - term) if (col % 2 == 1) else (total + term)
    return total


def bezout_zz(f_zz, g_zz):
    """Return (Q, R, C) with Q, R in Z[m], C positive int, and f*Q + g*R == C identically in Z[m]."""
    f_qq = f_zz.set_domain(QQ)
    g_qq = g_zz.set_domain(QQ)
    s, t, h = gcdex(f_qq, g_qq)
    if h.degree() != 0:
        return None
    h0 = h.TC()
    if h0 == 0:
        return None
    # s*f + t*g = h0 in Q[m]
    den = 1
    for poly_q in (s, t):
        for c in poly_q.all_coeffs():
            den = lcm(den, c.q)
    den = abs(int(den))
    c_num = h0 * den
    if c_num.q != 1:
        den = den * abs(int(c_num.q))
        c_num = h0 * den
    C = int(c_num)
    if C < 0:
        C = -C
        den = -den
    q_zz = Poly.from_list([int(c * den) for c in s.all_coeffs()], m, domain=ZZ)
    r_zz = Poly.from_list([int(c * den) for c in t.all_coeffs()], m, domain=ZZ)
    # Reduce by overall gcd of (Q, R, C)
    g_all = C
    for c in q_zz.all_coeffs():
        g_all = math.gcd(g_all, abs(int(c)))
    for c in r_zz.all_coeffs():
        g_all = math.gcd(g_all, abs(int(c)))
    if g_all > 1:
        C = C // g_all
        q_zz = Poly.from_list([int(c) // g_all for c in q_zz.all_coeffs()], m, domain=ZZ)
        r_zz = Poly.from_list([int(c) // g_all for c in r_zz.all_coeffs()], m, domain=ZZ)
    # Verify exact identity over Z[m]
    lhs = f_zz * q_zz + g_zz * r_zz
    if lhs != Poly(C, m, domain=ZZ):
        return None
    return q_zz, r_zz, C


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
        witness_composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                witness_composite = False
                break
        if witness_composite:
            return False
    return True


def certify_prime(n, cache):
    if n in cache:
        return cache[n]
    if n < (1 << 64):
        ok = det_mr_u64(n)
        res = (ok, "mr_u64")
        cache[n] = res
        return res
    fac = factorint(n - 1)
    prod = 1
    for p, e in fac.items():
        prod = prod * (p ** e)
    if prod != n - 1:
        res = (False, "factor_n_minus_1_incomplete")
        cache[n] = res
        return res
    primes = sorted(fac.keys())
    for p in primes:
        sub_ok, _ = certify_prime(p, cache)
        if not sub_ok:
            res = (False, "subprime_failed")
            cache[n] = res
            return res
    for a in range(2, 500):
        if pow(a, n - 1, n) != 1:
            continue
        if all(math.gcd(pow(a, (n - 1) // p, n) - 1, n) == 1 for p in primes):
            res = (True, "lucas_n_minus_1")
            cache[n] = res
            return res
    res = (False, "no_lucas_witness")
    cache[n] = res
    return res


def roots_mod_q(f_zz, q):
    def trim(arr):
        i = 0
        while i < len(arr) and arr[i] == 0:
            i += 1
        return arr[i:]

    f_list = trim([int(c) % q for c in f_zz.all_coeffs()])
    if len(f_list) <= 1:
        return []
    x_poly = [1, 0]
    xq = gf_pow_mod(x_poly, q, f_list, q, ZZ)
    g = trim(gf_gcd(f_list, gf_sub(xq, x_poly, q, ZZ), q, ZZ))
    if len(g) <= 1:
        return []
    g_poly = Poly.from_list(g, m, domain=GF(q))
    _, facs = factor_list(g_poly)
    roots = []
    for lf, _ in facs:
        if lf.degree() == 1:
            cs = [int(c) for c in lf.all_coeffs()]
            r = (-cs[1] * pow(cs[0], -1, q)) % q
            if r != 0 and r != 1:
                roots.append(r)
    return sorted(set(roots))


@lru_cache(100000)
def k_mod(u, v, c, d, mv, q):
    if min(u, v, c, d) < 0 or u + v != c + d:
        return 0
    total = 0
    for j in range(d + 1):
        if 0 <= v - j <= c:
            total += math.comb(c, v - j) * math.comb(d, j) * pow(mv, j, q)
    return total % q


def rank_mod(M, q):
    mat = [[x % q for x in row] for row in M]
    r = 0
    for j in range(len(mat[0])):
        i = next((idx for idx in range(r, len(mat)) if mat[idx][j] % q), None)
        if i is None:
            continue
        mat[r], mat[i] = mat[i], mat[r]
        inv = pow(mat[r][j], -1, q)
        mat[r] = [(v * inv) % q for v in mat[r]]
        for idx in range(len(mat)):
            if idx != r:
                fac = mat[idx][j]
                if fac:
                    mat[idx] = [(v - fac * t) % q for v, t in zip(mat[idx], mat[r])]
        r += 1
    return r


def main():
    ast_ok, ast_counts = check_ast_0_0_0(__file__)
    if not ast_ok:
        fail(f"AST 0/0/0 failed: {ast_counts}")

    repo_dir = os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w80")
    council_dir = os.path.join(
        repo_dir,
        "erdos-203",
        "astra63-frontier",
        "waves48-63-audit-notes",
        "wave80",
        "review",
        "council",
    )
    rank_ext_path = Path(os.path.join(council_dir, "rank_extended.json"))
    res_next_path = Path(os.path.join(council_dir, "resultant_next.json"))
    if not rank_ext_path.is_file() or not res_next_path.is_file():
        fail(f"Missing council artifacts in {council_dir}")

    rank_ext = json.loads(rank_ext_path.read_text(encoding="utf-8"))
    res_next = json.loads(res_next_path.read_text(encoding="utf-8"))

    # Expected counts from resultant_next.json
    expected_inconsistent = [x for x in res_next if x.get("r2") == 3 and x.get("s", -1) > x.get("r", -1)]
    expected_rank_pairs = Counter((x["r"], x["s"]) for x in expected_inconsistent)

    prime_cache = {}
    factor_ledger = []
    strata_resultants_computed = 0
    strata_completely_factored = 0
    bezout_verified_count = 0
    max_resultant_gcd_bits = 0
    exceptional_proper_primes_total = 0
    unique_proper_primes = set()
    pocklington_certs_gt64 = []
    consistent_exceptions = []
    inconsistent_strata_rank_pairs = Counter()
    all_shapes_seen = set()
    shapes_purely_inconsistent = set()
    shape_has_other_factor = set()

    # Track per-shape q <= 307 consistent counts from our 56 strata
    q_le_307_consistent_by_shape = Counter()
    q_le_307_inconsistent_by_shape = Counter()
    # Also verify exact match against rank_extended.json
    ext_shape_cons = Counter()
    ext_shape_incons = Counter()
    for entry in rank_ext.get("shapes", []):
        sh_t = tuple(entry["shape"])
        if entry["result"] == "w4_consistent":
            ext_shape_cons[sh_t] += entry["n"]
        elif entry["result"] == "w4_inconsistent":
            ext_shape_incons[sh_t] += entry["n"]

    for a in range(3, 12):
        for d in range(2, (a + 9) // 2 + 1):
            sh = (a, 11, a + 9 - d, d)
            all_shapes_seen.add(sh)
            a_, b_, c_, d_ = sh
            h = [
                Poly(x, m, domain=ZZ)
                for x in [
                    -m * a_ * (a_ + 1),
                    b_ * (b_ + 1),
                    (m - 1) * c_ * (c_ - 1),
                    -m * (m - 1) * d_ * (d_ - 1),
                ]
            ]
            M2 = mat_zz(sh, 2)
            M4 = mat_zz(sh, 4)
            act = [j for j, n_val in enumerate(sh) if n_val >= 4]
            A = [[row[j] for j in act] for row in M4]
            rhs = []
            for t in range(5):
                z = Poly(0, m, domain=ZZ)
                for j, l in combinations(range(4), 2):
                    z = z + h[j] * h[l] * coeff_zz(sh, 4, t, [2 * (i == j or i == l) for i in range(4)])
                if a_ < 4:
                    z = z + (h[0] ** 2) * M4[t][0]
                rhs.append(-z)
            Ab = [row + [y] for row, y in zip(A, rhs)]
            K0 = K_zz(a_ - 1, b_ - 1, c_, d_)
            cont_k0, facs = factor_list(K0)

            M2_qq = [[p.set_domain(QQ) for p in row] for row in M2]
            A_qq = [[p.set_domain(QQ) for p in row] for row in A]
            Ab_qq = [[p.set_domain(QQ) for p in row] for row in Ab]

            has_incons = False
            has_other = False
            for f, _e in facs:
                if f.degree() == 1 and (f.eval(0) == 0 or f.eval(1) == 0):
                    continue
                f_qq = f.set_domain(QQ)
                r2 = rank_qf(M2_qq, f_qq)
                if r2 != 3:
                    has_other = True
                    continue
                r = rank_qf(A_qq, f_qq)
                s = rank_qf(Ab_qq, f_qq)
                if s <= r:
                    has_other = True
                    continue
                has_incons = True
                inconsistent_strata_rank_pairs[(r, s)] += 1

                # Verify f is primitive in Z[m]
                cont_f = 0
                for c_val in f.all_coeffs():
                    cont_f = math.gcd(cont_f, abs(int(c_val)))
                if cont_f != 1:
                    fail(f"Non-primitive factor f at {sh}: cont={cont_f}")

                k = r + 1
                rgcd = 0
                cgcd = 0
                nwit = 0
                for rs in combinations(range(len(Ab)), k):
                    for cs in combinations(range(len(Ab[0])), k):
                        sub = [[Ab[ri][ci] for ci in cs] for ri in rs]
                        G = det_poly_zz(sub)
                        if G.is_zero or G.set_domain(QQ).rem(f_qq).is_zero:
                            continue
                        res_val = abs(int(resultant(f, G, m)))
                        if res_val == 0:
                            fail(f"Zero resultant for coprime f, G at {sh}")
                        rgcd = math.gcd(rgcd, res_val)
                        bz = bezout_zz(f, G)
                        if bz is None:
                            fail(f"Bezout certificate failed at {sh}")
                        bezout_verified_count += 1
                        cgcd = math.gcd(cgcd, bz[2])
                        nwit += 1

                if nwit == 0 or rgcd == 0:
                    fail(f"No witness minor found for inconsistent stratum {sh}")

                strata_resultants_computed += 1
                bits = rgcd.bit_length()
                if bits > max_resultant_gcd_bits:
                    max_resultant_gcd_bits = bits

                fac = factorint(rgcd)
                prod = 1
                all_certified = True
                for p, ex in fac.items():
                    prod = prod * (p ** ex)
                    ok_p, method_p = certify_prime(p, prime_cache)
                    if not ok_p:
                        all_certified = False
                    if p >= (1 << 64):
                        pocklington_certs_gt64.append({
                            "shape": list(sh),
                            "prime": str(p),
                            "bits": p.bit_length(),
                            "certified": ok_p,
                            "method": method_p,
                        })
                if prod != rgcd or not all_certified:
                    fail(f"Factorization/certification failed for {sh}")
                strata_completely_factored += 1
                factor_ledger.append({"shape":list(sh),"f":str(f.as_expr()),"resultant_gcd":str(rgcd),"bezout_gcd":str(cgcd),"factorization":{str(p):int(e) for p,e in fac.items()}})

                # Verify content of K0 only has primes <= max(sh)
                if cont_k0 > 1:
                    for p in factorint(cont_k0):
                        if p > max(sh):
                            fail(f"Unexpected content prime {p} > max({sh})")

                prop_primes = sorted(p for p in fac if p > max(sh))
                exceptional_proper_primes_total += len(prop_primes)
                for q in prop_primes:
                    unique_proper_primes.add(q)
                    for m0 in roots_mod_q(f, q):
                        if k_mod(a_ - 1, b_ - 1, c_, d_, m0, q) != 0:
                            fail(f"K0 nonzero at {sh}, q={q}, m0={m0}")
                        if cgcd % q != 0:
                            fail(f"Proper exception prime q={q} does not divide Bezout C_gcd at {sh}")

                        def cm(w, tw, ds):
                            return k_mod(a_ - 1 - w + tw + ds[0], b_ - 1 - tw + ds[1], c_ - ds[2], d_ - ds[3], m0, q)

                        M2_q = [[cm(2, tw, [2 * (i == j) for i in range(4)]) for j in range(4)] for tw in range(3)]
                        if rank_mod(M2_q, q) != 3:
                            continue
                        hv = [
                            (-m0 * a_ * (a_ + 1)) % q,
                            (b_ * (b_ + 1)) % q,
                            ((m0 - 1) * c_ * (c_ - 1)) % q,
                            (-m0 * (m0 - 1) * d_ * (d_ - 1)) % q,
                        ]
                        if not any(hv) or any(sum(x * y for x, y in zip(row, hv)) % q for row in M2_q):
                            fail(f"Kernel verification failed at {sh}, q={q}, m0={m0}")
                        M4_q = [[cm(4, tw, [4 * (i == j) for i in range(4)]) for j in range(4)] for tw in range(5)]
                        rows = [[row[j] for j in act] for row in M4_q]
                        rh = []
                        for tw in range(5):
                            zv = 0
                            for j, l in combinations(range(4), 2):
                                zv += hv[j] * hv[l] * cm(4, tw, [2 * (i == j or i == l) for i in range(4)])
                            if a_ < 4:
                                zv += hv[0] * hv[0] * M4_q[tw][0]
                            rh.append((-zv) % q)
                        rq = rank_mod(rows, q)
                        raq = rank_mod([row + [y] for row, y in zip(rows, rh)], q)
                        if raq == rq:
                            consistent_exceptions.append({
                                "shape": list(sh),
                                "q": str(q),
                                "m0": str(m0),
                                "r": rq,
                                "s": raq,
                            })
                            if q <= 307:
                                q_le_307_consistent_by_shape[sh] += 1
                        else:
                            if q <= 307:
                                q_le_307_inconsistent_by_shape[sh] += 1

            if has_incons and not has_other:
                shapes_purely_inconsistent.add(sh)
            if has_other:
                shape_has_other_factor.add(sh)

    # Reconcile q <= 307 consistent counts on all purely-inconsistent shapes against rank_extended.json
    reconcile_mismatches = []
    for sh in sorted(shapes_purely_inconsistent):
        got = q_le_307_consistent_by_shape[sh]
        exp = ext_shape_cons[sh]
        if got != exp:
            reconcile_mismatches.append({"shape": list(sh), "got": got, "expected": exp})

    # Reconcile total rank pairs against resultant_next.json
    pairs_match = (inconsistent_strata_rank_pairs == expected_rank_pairs)
    all_56_ok = (strata_resultants_computed == 56 and len(expected_inconsistent) == 56)
    all_factored_ok = (strata_completely_factored == 56)
    q307_ok = (len(reconcile_mismatches) == 0)
    all_gt64_certified = all(c["certified"] for c in pocklington_certs_gt64)

    checks = {
        "ast_0_0_0": ast_ok,
        "all_56_strata_resultants_computed": all_56_ok,
        "all_56_strata_completely_factored": all_factored_ok,
        "all_gt64_primes_pocklington_certified": all_gt64_certified,
        "rank_pairs_match_resultant_next": pairs_match,
        "q_le_307_reconciled": q307_ok,
    }
    errors = []
    for k, v in checks.items():
        if not v:
            errors.append(f"check_failed:{k}")

    result = {
        "track": "T01",
        "status": "PASS" if not errors else "FAIL",
        "skipped": [],
        "errors": errors,
        "inconsistent_strata_total": 56,
        "strata_resultants_computed": strata_resultants_computed,
        "strata_completely_factored": strata_completely_factored,
        "exceptional_proper_primes_total": exceptional_proper_primes_total,
        "exceptional_proper_primes_unique": len(unique_proper_primes),
        "w4_consistent_exceptions_total": len(consistent_exceptions),
        "w4_consistent_exceptions_q_le_307": sum(q_le_307_consistent_by_shape.values()),
        "w4_consistent_exceptions_q_gt_307": len(consistent_exceptions) - sum(q_le_307_consistent_by_shape.values()),
        "max_resultant_gcd_bits": max_resultant_gcd_bits,
        "bezout_identities_verified": bezout_verified_count,
        "primes_gt_64_bits_certified": pocklington_certs_gt64,
        "purely_inconsistent_shapes_reconciled": len(shapes_purely_inconsistent),
        "rank_pair_counts": {f"{r}/{s}": cnt for (r, s), cnt in sorted(inconsistent_strata_rank_pairs.items())},
        "reconcile_mismatches": reconcile_mismatches,
        "factor_ledger":factor_ledger,
        "consistent_exceptions":consistent_exceptions,
        "checks": checks,
    }
    print(json.dumps(result))
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
