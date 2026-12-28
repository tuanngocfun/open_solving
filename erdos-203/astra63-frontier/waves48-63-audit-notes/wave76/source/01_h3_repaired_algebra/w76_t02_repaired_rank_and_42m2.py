"""Wave 76 Track 2: Fail-closed repaired T02 verifier.

- Pure integer / exact modular arithmetic (AST 0/0/0: no float literals, no assert, no ast.Div).
- Never swallows exceptions (strict fail-closed on any unexpected nullity or solver error).
- Honors ERDOS_REPO_DIR (defaults to /tmp/repo_w76).
- Unconditionally trial-certifies all 35 M_2 primes (up to 25,120,079,551,667, cutoff 5,011,993)
  plus known M_3 prime q=35837.
- Executes exact 2-coordinate projective remainder elimination on all 42/42 M_2 candidates
  using SHA-pinned W67 check_large_q_remainders.py primitives (calc, extend, solve, get_M).
- Explicitly includes and verifies elimination of known M_3 (3, 11, 10, 2), q=35837, m=27245.
"""
import ast
import hashlib
import math
import os
import re
import runpy
import sys
import time
from collections import Counter
from pathlib import Path

EXPECTED_W67_SHA256 = "1c8b65f90a4d9e4d245b70511b5634ba49aa803dd0ee01db0a8b6217536be9c7"
KNOWN_M3_CASE = ((3, 11, 10, 2), 35837, 27245)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def trial_is_prime_exact(n):
    """Unconditional integer trial division through isqrt(n) using 6k+-1 wheel."""
    limit = math.isqrt(n)
    if n < 2:
        return False, limit
    if n == 2 or n == 3:
        return True, limit
    if n % 2 == 0 or n % 3 == 0:
        return False, limit
    d = 5
    while d <= limit:
        if n % d == 0 or n % (d + 2) == 0:
            return False, limit
        d += 6
    return True, limit


def sqrt_mod_prime(a, p):
    """Exact Tonelli-Shanks square root modulo odd prime p. Raises if QNR."""
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    ls = pow(a, (p - 1) // 2, p)
    need(ls == 1, ("not a quadratic residue", a, p))
    if p % 4 == 3:
        r = pow(a, (p + 1) // 4, p)
        need((r * r) % p == a, ("tonelli-shanks check failed", a, p))
        return r
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    c = pow(z, q, p)
    r = pow(a, (q + 1) // 2, p)
    t = pow(a, q, p)
    m = s
    while t != 1:
        i = 1
        t2i = (t * t) % p
        while i < m and t2i != 1:
            t2i = (t2i * t2i) % p
            i += 1
        need(i < m, ("tonelli-shanks failed to converge", a, p))
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    need((r * r) % p == a, ("tonelli-shanks check failed", a, p))
    return r


def solve_homogeneous_quadratic_projective(A, B, C, q):
    """Exact projective roots (z, y) in P^1(F_q) of A*z^2 + B*z*y + C*y^2 = 0 (mod q).

    Returns list of normalized roots: (z, 1) for finite roots and (1, 0) for infinity.
    Assumes q is an odd prime and at least one of A, B, C is nonzero mod q.
    """
    A %= q
    B %= q
    C %= q
    need(A != 0 or B != 0 or C != 0, "degenerate zero quadratic constraint")
    roots = []
    if A == 0:
        roots.append((1, 0))
        if B != 0:
            z = (-C * pow(B, -1, q)) % q
            roots.append((z, 1))
        return roots
    disc = (B * B - 4 * A * C) % q
    inv_2A = pow((2 * A) % q, -1, q)
    if disc == 0:
        z = (-B * inv_2A) % q
        roots.append((z, 1))
    else:
        ls = pow(disc, (q - 1) // 2, q)
        if ls == 1:
            s = sqrt_mod_prime(disc, q)
            z1 = ((-B + s) * inv_2A) % q
            z2 = ((-B - s) * inv_2A) % q
            roots.append((z1, 1))
            if z2 != z1:
                roots.append((z2, 1))
        elif ls != q - 1:
            raise ValueError(("unexpected legendre symbol", ls, disc, q))
    for z, y in roots:
        need((A * z * z + B * z * y + C * y * y) % q == 0, ("bad projective root", z, y, A, B, C, q))
    return roots


def load_m2_candidates(log_path):
    candidates = set()
    for line in log_path.read_text().splitlines():
        mo = re.search(
            r"\[NEW>187\] M_2 (\([^)]*\)).* q=(\d+) roots=\[[^]]*\] K0_zero=(\[[^]]*\])",
            line,
        )
        if mo:
            tup = ast.literal_eval(mo.group(1))
            q = int(mo.group(2))
            for m in ast.literal_eval(mo.group(3)):
                candidates.add((tup, q, m))
    need(len(candidates) == 42, ("expected 42 M_2 candidates", len(candidates)))
    primes = sorted({q for _, q, _ in candidates})
    need(len(primes) == 35, ("expected 35 distinct M_2 primes", len(primes)))
    return sorted(candidates), primes


def verify_known_m3(calc, extend, solve, get_M, t, q, m):
    """Explicit fail-closed W67-equivalent elimination check for known M_3 case."""
    E0 = [[1] for _ in t]
    need(not any(calc(t, m, q, 0, E0)), ("M3 K0 nonzero", t, q, m))
    M1, _ = get_M(t, m, q, 1)
    sub = [[r[2], r[3]] for r in M1]
    sol, b = solve(sub, [0] * len(sub), q)
    need(sol == [0, 0] and not b, ("M3 centering determinant fail", t, q, m))
    E = [[1, 0] for _ in t]
    mats = {w: get_M(t, m, q, w) for w in range(2, max(t) + 1)}
    bases = {}
    for w, (M, _) in mats.items():
        part, basis = solve(M, [0] * len(M), q)
        need(part is not None, ("M3 zero impossible", t, q, m, w))
        expected_null = 1 if w <= 3 else 0
        need(len(basis) == expected_null, ("M3 unexpected nullity", t, q, m, w, len(basis)))
        if w <= 3:
            bases[w] = basis[0]

    def eval_ts(t0, s0, wmax):
        state = extend(
            extend(E, 2, [(t0 * x) % q for x in bases[2]], t),
            3,
            [(s0 * x) % q for x in bases[3]],
            t,
        )
        for w in range(4, wmax + 1):
            M, act = mats[w]
            residual = calc(t, m, q, w, state)
            part, basis = solve(M, [(-x) % q for x in residual], q)
            if part is None:
                return w
            need(not basis, ("M3 nonunique", t, q, m, w))
            v = [0] * 4
            for i, x in zip(act, part):
                v[i] = x
            state = extend(state, w, v, t)
            need(not any(calc(t, m, q, w, state)), ("M3 wrong elimination", t, q, m, w))
        return 0

    f_10 = eval_ts(1, 0, 6)
    f_01 = eval_ts(0, 1, 6)
    f_11 = eval_ts(1, 1, 5)
    need((f_10 == 4 and f_01 == 6) or (f_10 == 6 and f_01 == 6 and f_11 == 5), ("M3 no elimination", t, q, m, f_10, f_01, f_11))
    print(f"KNOWN_M3 {t} q={q} m={m} rk1=2 null2=1 null3=1 higher_null=0 fail_weights=({f_10},{f_01},{f_11}) ELIMINATED")


def main():
    t_total_start = time.perf_counter_ns()
    repo_dir = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w76"))
    audit_dir = repo_dir.joinpath("erdos-203", "astra63-frontier", "waves48-63-audit-notes")
    w67_checker = audit_dir.joinpath("wave67", "review", "derived-h3", "check_large_q_remainders.py")
    m2_log = audit_dir.joinpath("wave75", "review", "rank", "m2_only.log")

    need(w67_checker.is_file(), f"missing W67 checker: {w67_checker}")
    need(m2_log.is_file(), f"missing m2_only.log: {m2_log}")

    digest = hashlib.sha256(w67_checker.read_bytes()).hexdigest()
    need(digest == EXPECTED_W67_SHA256, ("W67 SHA256 mismatch", digest))
    print(f"W67_PIN_OK sha256={digest}")

    candidates, m2_primes = load_m2_candidates(m2_log)

    # Phase 1: Unconditional trial primality of all 35 M_2 primes + known M_3 q=35837
    t_prime_start = time.perf_counter_ns()
    all_primes = sorted(set(m2_primes) | {KNOWN_M3_CASE[1]})
    max_prime = max(all_primes)
    max_cutoff = math.isqrt(max_prime)
    for p in all_primes:
        ok, limit = trial_is_prime_exact(p)
        need(ok, ("COMPOSITE prime candidate", p))
        tag = "M2+M3" if (p in m2_primes and p == KNOWN_M3_CASE[1]) else ("M3" if p == KNOWN_M3_CASE[1] else "M2")
        print(f"PRIME_OK q={p} cutoff={limit} tag={tag}")
    t_prime_ns = time.perf_counter_ns() - t_prime_start
    print(f"PRIMALITY_CERTIFIED count={len(all_primes)} (35 M2 + 1 M3) max_q={max_prime} max_cutoff={max_cutoff} elapsed_ms={t_prime_ns // 1_000_000}")

    # Load SHA-pinned W67 primitives (fail closed if missing)
    w67_mod = runpy.run_path(str(w67_checker))
    calc = w67_mod["calc"]
    extend = w67_mod["extend"]
    solve = w67_mod["solve"]
    get_M = w67_mod["get_M"]

    # Phase 2: Explicit known M_3 elimination (NEVER omitted)
    t_m3_start = time.perf_counter_ns()
    verify_known_m3(calc, extend, solve, get_M, *KNOWN_M3_CASE)
    t_m3_ns = time.perf_counter_ns() - t_m3_start
    print(f"KNOWN_M3_DONE elapsed_ms={t_m3_ns // 1_000_000}")

    # Phase 3: Exact 2-coordinate projective remainder elimination on all 42/42 M_2 candidates
    t_m2_start = time.perf_counter_ns()
    prime_set = set(all_primes)
    counts = Counter()

    for t, q, m in candidates:
        need(11 < q < (1 << 64) and q in prime_set and max(t) < q, ("prime/proper", t, q, m))
        need(not any(calc(t, m, q, 0, [[1] for _ in t])), ("K0 nonzero", t, q, m))
        M1, _ = get_M(t, m, q, 1)
        center_sol = solve([[r[2], r[3]] for r in M1], [0] * len(M1), q)
        need(center_sol == ([0, 0], []), ("rk1 != 2", t, q, m, center_sol))

        E = [[1, 0] for _ in t]
        mats = {w: get_M(t, m, q, w) for w in range(2, max(t) + 1)}
        bases = {}
        for w, (M, _) in mats.items():
            part, basis = solve(M, [0] * len(M), q)
            need(part is not None, ("zero impossible", t, q, m, w))
            bases[w] = basis

        need(len(bases[2]) == 2, ("null2 != 2", t, q, m, len(bases[2])))
        need(all(len(v) == 0 for w, v in bases.items() if w >= 3), ("higher weight nullity nonzero", t, q, m, {w: len(v) for w, v in bases.items() if w >= 3}))

        def state2(z, y):
            v = [0, 0, 0, 0]
            for i, r, s in zip(mats[2][1], bases[2][0], bases[2][1]):
                v[i] = (z * r + y * s) % q
            return extend(E, 2, v, t)

        def next_weight(state, w):
            M, act = mats[w]
            r = calc(t, m, q, w, state)
            part, basis = solve(M, [(-z) % q for z in r], q)
            if part is None:
                return None
            need(not basis, ("nonunique solution", t, q, m, w))
            v = [0, 0, 0, 0]
            for i, z in zip(act, part):
                v[i] = z
            st = extend(state, w, v, t)
            need(not any(calc(t, m, q, w, st)), ("residual nonzero after step", t, q, m, w))
            return st

        def r4(z, y):
            st = next_weight(state2(z, y), 3)
            need(st is not None, ("w3 unexpectedly failed", t, q, m, z, y))
            return calc(t, m, q, 4, st)

        L = mats[4][0]
        left = solve(list(zip(*L)), [0] * len(L[0]), q)[1]
        rr = [r4(1, 0), r4(0, 1), r4(1, 1)]
        constraints = []
        for lvec in left:
            A, C, T = [sum(u * v for u, v in zip(lvec, r)) % q for r in rr]
            B = (T - A - C) % q
            if A or B or C:
                constraints.append((A, B, C))
        need(constraints, ("no w4 projective restriction", t, q, m))

        A0, B0, C0 = constraints[0]
        projective = solve_homogeneous_quadratic_projective(A0, B0, C0, q)
        projective = [
            (z, y)
            for z, y in projective
            if all((a * z * z + b * z * y + c * y * y) % q == 0 for a, b, c in constraints)
        ]

        fail = []
        if not projective:
            counts["w4"] += 1
        else:
            for z, y in projective:
                st = state2(z, y)
                for w in range(3, 7):
                    st = next_weight(st, w)
                    if st is None:
                        fail.append(w)
                        break
                else:
                    raise ValueError(("surviving projective point", t, q, m, z, y))
            need(all(w == 6 for w in fail), ("unexpected failure weight", t, q, m, fail))
            counts["w6"] += 1
            counts["w6_roots"] += len(projective)

        print(f"M2_OK {t} q={q} m={m} rk1=2 null2=2 constraints={constraints} projective={projective} fail={fail} ELIMINATED")

    t_m2_ns = time.perf_counter_ns() - t_m2_start
    t_total_ns = time.perf_counter_ns() - t_total_start

    need(counts["w4"] == 17, ("expected 17 w4 eliminations", counts["w4"]))
    need(counts["w6"] == 25, ("expected 25 w6 eliminations", counts["w6"]))
    need(counts["w6_roots"] == 50, ("expected 50 w6 projective roots", counts["w6_roots"]))

    print(
        f"M2_SUMMARY total=42 w4_qnr={counts['w4']} w6_cases={counts['w6']} "
        f"w6_roots={counts['w6_roots']} elapsed_ms={t_m2_ns // 1_000_000}"
    )
    print(
        f"PASS_ALL m2=42/42 m2_primes=35/35 known_m3=1/1 total_elapsed_ms={t_total_ns // 1_000_000}"
    )


if __name__ == "__main__":
    main()
