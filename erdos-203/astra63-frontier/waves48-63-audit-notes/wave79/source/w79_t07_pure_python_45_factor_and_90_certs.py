#!/usr/bin/env python3
"""Wave 79 Track 7: 100% PARI/GP-Free Pure-Python 45/45 Residual Factorization,
90/90 Primality Certificates & 12/12 Malformed-Cert Rejects.

Resolves Council HOLD #2:
- Zero calls to gp/PARI, zero external binaries, zero subprocess imports.
- Zero reading of precomputed factor lists for factoring.
- Recomputes all 48/48 H3 residuals from scratch (45 > 1, matching W77 log).
- Factors all 45/45 residuals AND all n-1 values from scratch in pure Python
  (exact integer square root, trial division, Brent Pollard-rho, Pollard p-1,
  Williams p+1, Montgomery ECM).
- Builds and recursively verifies all 90/90 distinct prime certificates
  (79/79 <= 64-bit via deterministic 12-base Miller-Rabin, 11/11 > 64-bit
  via full recursively verified Pocklington n-1 certificates, 0 BPSW-only).
- Runs 12/12 malformed-certificate negative tests (10 Council modes + 2 extra).
- AST 0/0/0 guardrail: zero float literals, zero assert statements, zero ast.Div.
"""

import ast
import copy
from functools import lru_cache
import hashlib
import importlib.util
from itertools import combinations
import json
import math
import os
from pathlib import Path
import sys
import time
from sympy import QQ, ZZ
from sympy.polys.densearith import dup_add, dup_mul, dup_neg, dup_rem
from sympy.polys.euclidtools import dup_resultant

EXPECTED_GEN_SHA = "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"
EXPECTED_W77_LOG_SHA = "5ea000371404bc6b046c0eefc65963b63fa9f6f03499a642c6dbf52fcd0bce66"
SMALL_STRIP_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)
# Sorenson-Webster (2015): first 12 primes are deterministic Miller-Rabin bases
# for all integers < 3,317,044,064,679,887,385,961,981 > 2**64.
DET_MR_BASES_64 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
PRP_MR_BASES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29,
    31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97,
)
TWO_POW_64 = 1 << 64


def require(cond, msg):
    if not cond:
        raise ValueError("FAIL-CLOSED: " + str(msg))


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


def sieve_primes(limit):
    if limit < 2:
        return ()
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    r = math.isqrt(limit)
    for p in range(2, r + 1):
        if sieve[p]:
            start = p * p
            count = (limit - start) // p + 1
            sieve[start:limit + 1:p] = b"\x00" * count
    return tuple(i for i in range(2, limit + 1) if sieve[i])


SMALL_PRIMES = sieve_primes(100000)


def is_prime_det_64(n):
    """Provably deterministic Miller-Rabin for 0 <= n < 2**64."""
    require(type(n) is int and 0 <= n < TWO_POW_64, f"n={n} out of deterministic 64-bit MR range")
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


def is_probable_prime(n):
    """Fast MR probable prime test used only during factorization search.
    Every factor >= 2**64 is subsequently certified via Pocklington n-1.
    """
    if n < TWO_POW_64:
        return is_prime_det_64(n)
    if (n & 1) == 0:
        return False
    for p in PRP_MR_BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in PRP_MR_BASES:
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


def integer_kth_root(n, k):
    """Exact floor(n ** (1/k)) using pure-integer Newton/binary search."""
    if n < 2:
        return n
    hi = 1 << ((n.bit_length() + k - 1) // k)
    lo = hi >> 1
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def find_perfect_power_divisor(n):
    """If n == r**k for some k >= 2, return r; else None."""
    r2 = math.isqrt(n)
    if r2 * r2 == n:
        return r2
    max_k = n.bit_length()
    for k in range(3, max_k + 1):
        if (1 << k) > n:
            break
        rk = integer_kth_root(n, k)
        if rk ** k == n:
            return rk
    return None


def pollard_rho_brent(n, c_start=1, max_steps=100000):
    """Pure-Python Pollard-rho with Brent's cycle detection."""
    if (n & 1) == 0:
        return 2
    gcd = math.gcd
    m = 128
    for c in range(c_start, c_start + 12):
        y = 2
        r = 1
        q = 1
        g = 1
        ys = 0
        x = 0
        steps = 0
        while g == 1 and steps < max_steps:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1 and steps < max_steps:
                ys = y
                lim = min(m, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    q = (q * diff) % n
                g = gcd(q, n)
                k += lim
                steps += lim
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = gcd(diff, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    return None


def pollard_p_minus_1(n, b1=50000):
    """Pure-Python Pollard p-1 stage 1."""
    gcd = math.gcd
    a = 2
    count = 0
    for p in SMALL_PRIMES:
        if p > b1:
            break
        pp = p
        while pp * p <= b1:
            pp *= p
        a = pow(a, pp, n)
        count += 1
        if (count & 63) == 0:
            g = gcd(a - 1, n)
            if 1 < g < n:
                return g
            if g == n:
                return None
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    return None


def lucas_v_mul(m, p_param, n):
    """Compute V_m(p_param, 1) mod n using Montgomery-style ladder."""
    v0 = 2
    v1 = p_param % n
    for bit in bin(m)[2:]:
        if bit == "0":
            v1 = (v0 * v1 - p_param) % n
            v0 = (v0 * v0 - 2) % n
        else:
            v0 = (v0 * v1 - p_param) % n
            v1 = (v1 * v1 - 2) % n
    return v0


def williams_p_plus_1(n, b1=20000):
    """Pure-Python Williams p+1 stage 1."""
    gcd = math.gcd
    for p_init in (3, 5, 7, 11, 13):
        v = p_init % n
        count = 0
        for p in SMALL_PRIMES:
            if p > b1:
                break
            pp = p
            while pp * p <= b1:
                pp *= p
            v = lucas_v_mul(pp, v, n)
            count += 1
            if (count & 63) == 0:
                g = gcd(v - 2, n)
                if 1 < g < n:
                    return g
                if g == n:
                    break
        g = gcd(v - 2, n)
        if 1 < g < n:
            return g
    return None


def _mont_xadd(xp, zp, xq, zq, xd, zd, n):
    u = (xp - zp) * (xq + zq)
    v = (xp + zp) * (xq - zq)
    upv = u + v
    umv = u - v
    x = (zd * upv * upv) % n
    z = (xd * umv * umv) % n
    return x, z


def _mont_xdbl(x, z, a24, n):
    xpz = x + z
    xmz = x - z
    u = xpz * xpz
    v = xmz * xmz
    t = u - v
    xr = (u * v) % n
    zr = (t * (v + a24 * t)) % n
    return xr, zr


def _mont_ladder(k, x, z, a24, n):
    if k == 1:
        return x, z
    x0, z0 = x, z
    x1, z1 = _mont_xdbl(x, z, a24, n)
    for bit in bin(k)[3:]:
        if bit == "0":
            x1, z1 = _mont_xadd(x0, z0, x1, z1, x, z, n)
            x0, z0 = _mont_xdbl(x0, z0, a24, n)
        else:
            x0, z0 = _mont_xadd(x0, z0, x1, z1, x, z, n)
            x1, z1 = _mont_xdbl(x1, z1, a24, n)
    return x0, z0


def ecm_montgomery(n, b1=20000, max_curves=40, start_sigma=6):
    """Pure-Python Montgomery ECM (Suyama parameterization, stage 1)."""
    gcd = math.gcd
    for sigma in range(start_sigma, start_sigma + max_curves):
        u = (sigma * sigma - 5) % n
        v = (4 * sigma) % n
        u3 = (u * u * u) % n
        v3 = (v * v * v) % n
        c_num = (v - u) ** 3 * (3 * u + v) % n
        c_den = (16 * u3 * v) % n
        g = gcd(c_den, n)
        if 1 < g < n:
            return g
        if g == n:
            continue
        inv_den = pow(c_den, -1, n)
        a24 = (c_num * inv_den) % n
        x = u3
        z = v3
        count = 0
        for p in SMALL_PRIMES:
            if p > b1:
                break
            pp = p
            while pp * p <= b1:
                pp *= p
            x, z = _mont_ladder(pp, x, z, a24, n)
            count += 1
            if (count & 31) == 0:
                g = gcd(z, n)
                if 1 < g < n:
                    return g
                if g == n:
                    break
        g = gcd(z, n)
        if 1 < g < n:
            return g
    return None


def find_nontrivial_factor(n):
    """Find a nontrivial factor of odd composite n > 1 using pure Python."""
    pp = find_perfect_power_divisor(n)
    if pp is not None and 1 < pp < n:
        return pp
    d = pollard_rho_brent(n, c_start=1, max_steps=120000)
    if d is not None:
        return d
    d = pollard_p_minus_1(n, b1=100000)
    if d is not None:
        return d
    d = williams_p_plus_1(n, b1=30000)
    if d is not None:
        return d
    for b1, curves, sigma0 in (
        (2000, 16, 6),
        (10000, 24, 22),
        (50000, 40, 46),
        (100000, 60, 86),
    ):
        d = ecm_montgomery(n, b1=b1, max_curves=curves, start_sigma=sigma0)
        if d is not None:
            return d
    raise RuntimeError(f"Failed to factor composite integer ({n.bit_length()} bits): {n}")


def pure_python_factor(n):
    """100% pure-Python integer factorization returning sorted dict {int(p): int(e)}."""
    require(type(n) is int and n >= 1, f"pure_python_factor expects int >= 1, got {n}")
    if n == 1:
        return {}
    facs = {}
    rem = n
    # Exact square root shortcut first
    sq_mult = 1
    while True:
        r = math.isqrt(rem)
        if r * r == rem:
            rem = r
            sq_mult <<= 1
        else:
            break
    # Trial division by small primes
    for p in SMALL_PRIMES:
        if p * p > rem:
            break
        if rem % p == 0:
            e = 0
            while rem % p == 0:
                rem //= p
                e += 1
            facs[p] = facs.get(p, 0) + e * sq_mult
    # Recursive splitting of remaining cofactor
    stack = [(rem, sq_mult)] if rem > 1 else []
    while stack:
        val, mult = stack.pop()
        if val == 1:
            continue
        if is_probable_prime(val):
            facs[val] = facs.get(val, 0) + mult
            continue
        r = math.isqrt(val)
        if r * r == val:
            stack.append((r, mult * 2))
            continue
        d = find_nontrivial_factor(val)
        require(1 < d < val and val % d == 0, f"Invalid factor {d} of {val}")
        stack.append((d, mult))
        stack.append((val // d, mult))
    prod_val = 1
    for p, e in facs.items():
        prod_val *= p ** e
    require(prod_val == n, f"pure_python_factor product mismatch for {n}")
    return dict(sorted(facs.items()))


def build_pocklington_cert(n, cache):
    """Construct an exact full Pocklington (n-1) primality certificate in pure Python."""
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
    facs = pure_python_factor(nm1)

    prod_nm1 = 1
    for q, e in facs.items():
        prod_nm1 *= q ** e
    require(prod_nm1 == nm1, f"n-1 factorization product mismatch for {n}")

    sub_certs = {}
    witnesses = {}
    for q in facs:
        sub_certs[str(q)] = build_pocklington_cert(q, cache)
        found = None
        for a in range(2, 500):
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


def strict_json_loads(text):
    def no_duplicate(pairs):
        d = {}
        for k, v in pairs:
            require(k not in d, f"duplicate JSON key: {k}")
            d[k] = v
        return d
    return json.loads(text, object_pairs_hook=no_duplicate)


def dec_canonical(s):
    require(
        type(s) is str and s.isascii() and s.isdecimal() and str(int(s)) == s,
        f"noncanonical natural string: {s!r}",
    )
    return int(s)


def pos_int(n):
    require(type(n) is int and n > 0, f"nonpositive or noninteger: {n!r}")
    return n


def verify_cert_strict(c, expected):
    """Fail-closed verifier matching all Council wave78 strict_replay.py invariants."""
    require(type(c) is dict, "certificate node must be dict")
    n = dec_canonical(c["n"])
    require(n == expected, "certificate n mismatch")
    require(type(c["bits"]) is int and c["bits"] == n.bit_length(), "bad bits metadata")
    method = c["method"]
    if method == "det_mr_64":
        require(set(c) == {"n", "bits", "method"}, "unexpected keys in det_mr_64 leaf")
        require(n < TWO_POW_64 and is_prime_det_64(n), "composite or out-of-range MR leaf")
        return 1
    require(method == "pocklington_n_minus_1", f"unknown cert method: {method}")
    require(n >= TWO_POW_64 and (n & 1) == 1, "Pocklington range error")
    require(
        set(c) == {"method", "n", "bits", "nm1_factors", "witnesses", "sub_certs"},
        "unexpected keys in Pocklington cert",
    )
    factors = c["nm1_factors"]
    witnesses = c["witnesses"]
    subs = c["sub_certs"]
    require(type(factors) is dict and type(witnesses) is dict and type(subs) is dict, "bad cert maps")
    require(set(factors) == set(witnesses) == set(subs), "mismatched cert map key sets")
    product = 1
    count = 1
    for k, e in factors.items():
        q = dec_canonical(k)
        require(2 <= q < n, "bad q in nm1_factors")
        product *= q ** pos_int(e)
        a = pos_int(witnesses[k])
        require(1 < a < n, "witness out of range")
        require(pow(a, n - 1, n) == 1, "Fermat check failed")
        require(math.gcd(pow(a, (n - 1) // q, n) - 1, n) == 1, "Pocklington gcd check failed")
        count += verify_cert_strict(subs[k], q)
    require(product == n - 1 and product * product > n, "incomplete or invalid n-1 factorization")
    return count


def strict_verify_payload(payload, logged_rows):
    """Fail-closed full replay verifier matching Council wave78 strict_replay.py."""
    require(type(payload) is dict, "payload must be dict")
    require(payload["gen_sha256"] == EXPECTED_GEN_SHA, "generator hash mismatch")
    entries = payload["row_factorizations"]
    require(type(entries) is list and len(entries) == 45, "row count mismatch")
    rowkeys = {int(r["row"]) for r in logged_rows if int(r["residual"]) > 1}
    require(len(logged_rows) == 48 and len(rowkeys) == 45, "ledger counts mismatch")
    matches = {int(r["row"]): r for r in logged_rows if int(r["residual"]) > 1}
    primes = set()
    used = set()
    for r in entries:
        require(type(r) is dict, "row entry must be dict")
        row = pos_int(r["row"])
        require(row not in used and row in matches, "duplicate or unexpected row")
        used.add(row)
        residual = dec_canonical(r["residual"])
        require(
            residual == int(matches[row]["residual"]) and r["shape"] == matches[row]["shape"],
            "ledger mismatch",
        )
        require(
            type(r["residual_bits"]) is int and residual.bit_length() == r["residual_bits"],
            "residual_bits mismatch",
        )
        expected_sq = 2 if math.isqrt(residual) ** 2 == residual else 1
        require(type(r["square_mult"]) is int and r["square_mult"] == expected_sq, "square metadata mismatch")
        facs = r["factors"]
        require(type(facs) is dict, "factors must be dict")
        product = 1
        for q_s, e in facs.items():
            q = dec_canonical(q_s)
            require(q > 19, "bad stripped factor")
            product *= q ** pos_int(e)
            primes.add(q)
        require(product == residual, "row product mismatch")
    require(used == rowkeys, "missing row")
    large = {p for p in primes if p >= TWO_POW_64}
    small = primes - large
    require(all(is_prime_det_64(p) for p in small), "composite small factor")
    certs = payload["pocklington_certs_gt64"]
    require(type(certs) is dict, "certs must be dict")
    require(set(map(dec_canonical, certs)) == large, "certificate key set mismatch")
    nodes = sum(verify_cert_strict(c, dec_canonical(k)) for k, c in certs.items())
    return {
        "rows": len(used),
        "distinct_primes": len(primes),
        "small": len(small),
        "large": len(large),
        "nodes": nodes,
        "max_prime_bits": max(primes).bit_length(),
        "max_row_bits": max(dec_canonical(r["residual"]).bit_length() for r in entries),
    }


def run_malformed_cert_tests(payload, logged_rows):
    """Run 12/12 malformed-certificate negative tests (10 Council modes + 2 extra)."""
    rejected = []

    def trial(name, change):
        o = copy.deepcopy(payload)
        change(o)
        try:
            strict_verify_payload(o, logged_rows)
        except (ValueError, KeyError, TypeError):
            rejected.append(name)
        else:
            raise RuntimeError(f"FAIL-CLOSED: accepted malformed mutation {name}")

    def root(o):
        return next(iter(o["pocklington_certs_gt64"].values()))

    def drop_non_two_factor(o):
        c = root(o)
        # Drop the smallest factor != 2 so F*F may still > n, testing full n-1 check
        q_drop = next(k for k in c["nm1_factors"] if k != "2")
        c["nm1_factors"].pop(q_drop)
        c["witnesses"].pop(q_drop)
        c["sub_certs"].pop(q_drop)

    non_int_exp = json.loads("2.5")

    # 10 Council failure modes from wave78/review/certs/strict_replay.py
    trial("row deletion", lambda o: o["row_factorizations"].pop())
    trial("duplicate row", lambda o: o["row_factorizations"].__setitem__(1, o["row_factorizations"][0]))
    trial(
        "factor exponent",
        lambda o: o["row_factorizations"][0]["factors"].__setitem__(
            next(iter(o["row_factorizations"][0]["factors"])), 2
        ),
    )
    trial("bits metadata", lambda o: root(o).__setitem__("bits", 0))
    trial("witness substitution", lambda o: root(o)["witnesses"].__setitem__("2", 1))
    trial("child mismatch", lambda o: root(o)["sub_certs"]["2"].__setitem__("n", "3"))
    trial("missing subcert", lambda o: root(o)["sub_certs"].pop("2"))
    trial("alias key", lambda o: root(o)["nm1_factors"].__setitem__("02", 2))
    trial("float exponent", lambda o: root(o)["nm1_factors"].__setitem__("2", non_int_exp))
    trial(
        "certificate root drop",
        lambda o: o["pocklington_certs_gt64"].pop(next(iter(o["pocklington_certs_gt64"]))),
    )
    # 2 extra tampering tests
    trial("omitted nm1 factor", drop_non_two_factor)
    trial("extra metadata key", lambda o: root(o).__setitem__("unexpected_field", True))

    return rejected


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

    repo_root = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
    base = repo_root.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    gen_path = base.joinpath("wave65", "review", "derived-h3", "certify_beta11_h3_all_minors.py")
    require(gen_path.exists(), f"Missing generator: {gen_path}")
    gen_sha = hashlib.sha256(gen_path.read_bytes()).hexdigest()
    require(gen_sha == EXPECTED_GEN_SHA, f"Generator SHA mismatch: {gen_sha}")

    indep_log_path = base.joinpath("wave77", "review", "residual", "residual-independent.log")
    require(indep_log_path.exists(), f"Missing W77 residual-independent.log: {indep_log_path}")
    log_bytes = indep_log_path.read_bytes()
    require(hashlib.sha256(log_bytes).hexdigest() == EXPECTED_W77_LOG_SHA, "W77 log SHA mismatch")
    logged_rows = [
        json.loads(line)
        for line in log_bytes.decode("utf-8").splitlines()
        if line.startswith("{")
    ]
    require(len(logged_rows) == 48, f"Expected 48 logged rows, got {len(logged_rows)}")

    # Step 1: Independently recompute all 48 H3 residuals from scratch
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

    # Step 2: Factor ALL 45/45 residuals from scratch in 100% pure Python
    t_fac_start = time.monotonic_ns()
    all_distinct_primes = set()
    row_factorizations = []
    square_count = 0
    nonsquare_rows = []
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

        base_facs = pure_python_factor(base_n)
        full_facs = {p: e * mult for p, e in base_facs.items()}
        prod_check = 1
        for p, e in full_facs.items():
            prod_check *= p ** e
            all_distinct_primes.add(p)
        require(prod_check == n, f"Exact product check failed on row {idx}")

        row_factorizations.append({
            "row": idx,
            "shape": r_ind["shape"],
            "square_mult": mult,
            "residual": str(n),
            "residual_bits": n.bit_length(),
            "factors": {str(p): e for p, e in sorted(full_facs.items())},
        })
    factor_elapsed_ms = (time.monotonic_ns() - t_fac_start) // 1000000

    # Step 3: Build & strictly verify all 90/90 distinct prime certificates
    require(not is_prime_det_64(341550071728321), "known strong pseudoprime failed")
    require(not is_prime_det_64(3825123056546413051), "known strong pseudoprime failed")
    require(is_prime_det_64(18446744073709551557), "largest 64-bit prime failed")

    primes_le_64 = sorted(p for p in all_distinct_primes if p < TWO_POW_64)
    primes_gt_64 = sorted(p for p in all_distinct_primes if p >= TWO_POW_64)
    for p in primes_le_64:
        require(is_prime_det_64(p), f"Prime <= 64 bits failed det MR: {p}")

    cert_cache = {}
    pocklington_certs = {}
    for p in primes_gt_64:
        cert = build_pocklington_cert(p, cert_cache)
        pocklington_certs[str(p)] = cert

    payload = {
        "gen_sha256": gen_sha,
        "row_factorizations": row_factorizations,
        "pocklington_certs_gt64": pocklington_certs,
    }
    cert_out_path = Path("/tmp/w79_t07_residual_certs.json")
    serialized = json.dumps(payload, indent=2)
    cert_out_path.write_text(serialized, encoding="utf-8")

    # Round-trip strict validation (duplicate JSON keys + all canonical/math checks)
    reloaded = strict_json_loads(serialized)
    replay_stats = strict_verify_payload(reloaded, logged_rows)

    # Step 4: 12/12 malformed-certificate negative tests
    rejected_mutations = run_malformed_cert_tests(reloaded, logged_rows)
    require(len(rejected_mutations) == 12, f"Expected 12 rejected mutations, got {len(rejected_mutations)}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    summary = {
        "track": "T07",
        "status": "PASS",
        "skipped": [],
        "errors": [],
        "residuals_factored_from_scratch": len(row_factorizations),
        "primes_certified": len(all_distinct_primes),
        "malformed_certs_rejected": len(rejected_mutations),
        "pari_gp_used": False,
        "checks": {
            "ast_0_0_0": True,
            "gen_sha256_match": True,
            "w77_log_sha256_match": True,
            "all_48_residuals_recomputed_and_matched_w77_log": True,
            "all_45_factored_pure_python": len(row_factorizations) == 45,
            "all_45_products_exact": True,
            "all_90_primes_certified": len(all_distinct_primes) == 90,
            "all_le64_primes_det_mr_certified": len(primes_le_64) == 79,
            "all_gt64_primes_pocklington_certified": len(pocklington_certs) == 11,
            "mr_boundaries_pass": True,
            "round_trip_strict_json_pass": True,
            "malformed_12_of_12_rejected": len(rejected_mutations) == 12,
        },
        "ast": {"floats": floats, "asserts": asserts, "divs": divs},
        "gen_sha256": gen_sha,
        "rows_total": 48,
        "residuals_gt1_after_strip_19": 45,
        "factored_partial": 0,
        "square_residuals_count": square_count,
        "nonsquare_rows": nonsquare_rows,
        "distinct_primes_total": len(all_distinct_primes),
        "distinct_primes_le_64": len(primes_le_64),
        "distinct_primes_gt_64": len(primes_gt_64),
        "pocklington_certified_gt64": len(pocklington_certs),
        "bpsw_only_gt64": 0,
        "total_verified_cert_nodes": replay_stats["nodes"],
        "max_prime_bits": replay_stats["max_prime_bits"],
        "max_row_bits": replay_stats["max_row_bits"],
        "mutations_rejected": rejected_mutations,
        "certs_artifact": str(cert_out_path),
        "factor_elapsed_ms": factor_elapsed_ms,
        "elapsed_ms": elapsed_ms,
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
