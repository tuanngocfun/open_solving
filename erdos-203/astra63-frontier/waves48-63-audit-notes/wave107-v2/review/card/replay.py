"""Audit-proof mod-36 cardinality certificate: no finite pure or Theorem-4 hybrid cover with <= 1,505 primes (|P| >= 1,506)."""
import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd
from pathlib import Path

TOOLS_DIR = Path(__import__("os").environ["W107_TOOLS_DIR"])
DATA_DIR = Path(__import__("os").environ["W107_DATA_DIR"])
sys.path.insert(0, str(TOOLS_DIR))

from verify_mod36_cardinality1200 import SCALE, ceil_weight, inflation_factors, pick, self_test, worst
from verify_mod36_hybrid1200 import cube_measures, direct_checks
from verify_mod36_smooth53 import (
    CERTIFICATE, D, FIXED, POINTS, allowed, crt, factor_int,
    is_prime_exact, labels, norm, orbit_representatives, profile, require,
)

CAP = 60_000
BUDGET = 1505  # proves |P| >= 1506
SMALL_PCT = 26
LARGE_COUNT = 25
DIVS = (1, 2, 3, 4, 6, 9, 12, 18, 36)


def load_verified_pool(pool_path=DATA_DIR / "order60000_pool.txt"):
    rows = {}
    for line in pool_path.read_text().splitlines():
        p, e = map(int, line.split())
        require(p > 3 and p not in rows and 1 <= e <= CAP and is_prime_exact(p),
                f"invalid prime/order pair {(p, e)}")
        require(pow(2, e, p) == pow(3, e, p) == 1 and
                all(pow(2, e // q, p) != 1 or pow(3, e // q, p) != 1
                    for q in factor_int(e)), f"inexact joint order at {p}")
        rows[p] = e
    require(len(rows) == 9299, f"unexpected pool size: {len(rows)}")
    return rows


def tail_by_g_cap(inflations, g, cap=CAP):
    """Exact uniform upper bound on prod(c_q)/e over e > cap with gcd(e, 36) = g."""
    s = sorted((q, k) for q, k in inflations.items() if q <= 100)
    c = max((f for q, f in inflations.items() if q > 100), default=F(1))
    require(1 <= c < 101, f"large-coordinate inflation too large: {c}")
    require(101**3 > cap, "need larger large_count range")
    large_count = range(4) if c > 1 else range(1)

    def visit(i, d, w):
        z = max(w * c**n / max(cap + 1, d * 101**n) for n in large_count)
        if d >= cap + 1:
            return z
        for j in range(i, len(s)):
            q, k = s[j]
            z = max(z, visit(j + 1, d * q, w * k))
        return z

    return visit(0, g, F(1))


def odd_caps_cap(rows, anchors, cap=CAP):
    require(all(any((p - 1) % (q * q) != 0 for p in ps) for q, ps in anchors.items()),
            "a deletion coordinate has no saturated anchor")
    upper = {q: F(q * q, q * q - 1) for q in range(5, cap + 1, 2) if is_prime_exact(q)}
    upper.update(inflation_factors(anchors))

    def local(p, e, q):
        if q < 5:
            return F(1)
        ps = anchors.get(q, ())
        if len(ps) == 1 and norm(p, e, q) != norm(ps[0], rows[ps[0]], q):
            return F(1)
        return upper[q]

    return upper, local


def build_cap(rows, anchors, budget, *, cap=CAP, cases=None, fl=None, local=None, tail_multiplier=F(1), cube=False):
    if fl is None:
        fl = inflation_factors(anchors)
    used = set(FIXED)
    for q, ps in anchors.items():
        require(1 <= len(ps) < q and not used.intersection(ps), "invalid anchor count or repeated prime")
        require(all(p in rows and rows[p] % q == 0 and rows[p] % (q * q) != 0 for p in ps),
                "invalid anchor order")
        require(len({norm(p, rows[p], q) for p in ps}) == len(ps), "duplicate anchor direction")
        used.update(ps)
    data = []
    for p, e in rows.items():
        if p in used:
            continue
        f = factor_int(e)
        t = profile(p, e)
        c = F(t[0], e)
        for q in f:
            if local is not None:
                c *= local(p, e, q)
            elif q in fl and (len(anchors[q]) > 1 or norm(p, e, q) == norm(anchors[q][0], rows[anchors[q][0]], q)):
                c *= fl[q]
        b = 0 if f.keys() <= {2, 3} else 1 if gcd(e, 6) == 1 else 2
        saturated3 = e % 3 == 0 and ((p - 1) // e) % 3 != 0
        data.append((b, t, c, saturated3))

    tf = {g: tail_by_g_cap(fl, g, cap) for g in DIVS}

    def directions(q, a):
        m = q**a
        return [(1, b) for b in range(m)] + [(b, 1) for b in range(0, m, q)]

    types = defaultdict(list)
    for g in DIVS:
        m, n = gcd(g, 4), gcd(g, 9)
        d2 = directions(2, 1 if m == 2 else 2) if m > 1 else [(0, 0)]
        d3 = directions(3, 1 if n == 3 else 2) if n > 1 else [(0, 0)]
        types[g] = [(g, crt(a, c, m, n), crt(b, d, m, n)) for a, b in d2 for c, d in d3]

    if cases is None:
        measures = json.loads(CERTIFICATE.read_text())["weights"]
        reps = orbit_representatives(rows)
        require(len(measures) == len(reps), "missing mod-36 orbit measure")
        cases = zip(reps, measures)

    for rep, w in cases:
        require(len(w) == len(POINTS) and all(type(x) is int and x >= 0 for x in w) and sum(w) == D
                and all(allowed(i, rep) for i, x in enumerate(w) if x), "invalid mod-36 measure")

        @lru_cache(None)
        def mass(t, zero3=False):
            counts = [0] * t[0]
            for st, v in zip(labels(t), w):
                counts[st] += v
            return F(max(counts[::3] if zero3 else counts), D)

        upper = {g: max(g * mass(t) for t in types[g]) * tf[g] * tail_multiplier for g in DIVS}
        tails = [max(upper.values()), upper[1], max(upper.values())]
        pool = [[ceil_weight(z)] * budget for z in tails]
        for b, t, c, saturated3 in data:
            pool[b].append(ceil_weight(c * mass(t, cube and saturated3)))
        prefix = []
        for vals in pool:
            p = [0]
            for cv in sorted(vals, reverse=True)[:budget]:
                p.append(p[-1] + cv)
            prefix.append(p)
        yield rep, prefix, tails, tf


def main():
    self_test()
    rows = load_verified_pool()
    direct_checks(rows)
    anchors = pick(rows, small_pct=SMALL_PCT, large_count=LARGE_COUNT)
    count = sum(map(len, anchors.values()))
    print(f"CAP={CAP}, pool={len(rows)} primes, schedule=({SMALL_PCT}, {LARGE_COUNT}): "
          f"{count} anchors across {len(anchors)} coords, max_q={max(anchors)}", flush=True)

    # Pure 12/12
    print(f"\n--- PURE (budget={BUDGET}, proves |P|>={BUDGET+1}) ---", flush=True)
    pure_vals = []
    for rep, prefix, tails, tf in build_cap(rows, anchors, BUDGET):
        raw_b, alloc = worst(prefix, BUDGET)
        b = F(raw_b, SCALE**2)
        pure_vals.append(b)
        print(f"pure {rep} alloc={alloc} {float(b):.12f} {b} max_tail={float(max(tails)):.12e}", flush=True)
    require(len(pure_vals) == 12 and max(pure_vals) < 1, "pure exclusion failed")
    print(f"PURE WORST: {float(max(pure_vals)):.12f} ({max(pure_vals)}) PASS", flush=True)

    # Hybrid 12/12 noncube + 4/4 cube
    upper, local = odd_caps_cap(rows, anchors, CAP)
    for cube, cases in ((False, None), (True, list(cube_measures(rows)))):
        tag = "HYBRID_CUBE" if cube else "HYBRID_NONCUBE"
        print(f"\n--- {tag} (budget={BUDGET}, proves |P|>={BUDGET+1}) ---", flush=True)
        vals = []
        for rep, prefix, tails, tf in build_cap(rows, anchors, BUDGET, cases=cases, fl=upper, local=local,
                                                tail_multiplier=F(CAP + 1, CAP), cube=cube):
            raw_b, alloc = worst(prefix, BUDGET)
            b = F(raw_b, SCALE**2)
            vals.append(b)
            print(f"{tag.lower()} {rep} alloc={alloc} {float(b):.12f} {b} max_tail={float(max(tails)):.12e}", flush=True)
        require(len(vals) == (4 if cube else 12) and max(vals) < 1, f"{tag} exclusion failed")
        print(f"{tag} WORST: {float(max(vals)):.12f} ({max(vals)}) PASS", flush=True)


if __name__ == "__main__":
    main()
