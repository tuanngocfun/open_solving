import sys, json, time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, '/tmp/track7/tools')
from verify_mod36_smooth53 import (
    CERTIFICATE, FIXED, D, POINTS, allowed, crt, factor_int,
    is_prime_exact, labels, norm, orbit_representatives, profile, require,
)
from verify_mod36_cardinality1200 import SCALE, ceil_weight, inflation_factors, pick, worst

CAP = 60_000
DIVS = (1, 2, 3, 4, 6, 9, 12, 18, 36)

def tail_by_g_cap(inflations, g, cap=CAP):
    """Exact uniform upper bound on prod(c_q)/e over e > cap with gcd(e, 36) = g."""
    s = sorted((q, k) for q, k in inflations.items() if q <= 100)
    c = max((f for q, f in inflations.items() if q > 100), default=F(1))
    require(1 <= c < 101, f"large-coordinate inflation too large: {c}")
    # Since 101^3 = 1,030,301 > 60,001, beyond 3 large factors c/101 < 1 strictly decreases ratio.
    require(101**3 > cap, "increase large_count range for larger CAP")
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

def load_pool(path):
    rows = {}
    for line in Path(path).read_text().splitlines():
        p, e = map(int, line.split())
        rows[p] = e
    return rows

def row_profiles_fast(rows, anchors, fl):
    used = set(FIXED)
    for q, ps in anchors.items():
        used.update(ps)
    data = []
    for p, e in rows.items():
        if p in used:
            continue
        f = factor_int(e)
        t = profile(p, e)
        c = F(t[0], e)
        for q in f:
            if q in fl and (len(anchors[q]) > 1 or norm(p, e, q) == norm(anchors[q][0], rows[anchors[q][0]], q)):
                c *= fl[q]
        b = 0 if f.keys() <= {2, 3} else 1 if (e % 2 != 0 and e % 3 != 0) else 2
        data.append((b, t, c))
    return data

def build_types():
    def directions(q, a):
        m = q**a
        return [(1, b) for b in range(m)] + [(b, 1) for b in range(0, m, q)]
    from math import gcd
    types = defaultdict(list)
    for g in DIVS:
        m, n = gcd(g, 4), gcd(g, 9)
        d2 = directions(2, 1 if m == 2 else 2) if m > 1 else [(0, 0)]
        d3 = directions(3, 1 if n == 3 else 2) if n > 1 else [(0, 0)]
        types[g] = [(g, crt(a, c, m, n), crt(b, d, m, n)) for a, b in d2 for c, d in d3]
    return types

TYPES = build_types()

def eval_rep0_max_N(rows, anchors, w0, rep0, tail_mult=F(1), fl_override=None):
    fl = fl_override if fl_override is not None else inflation_factors(anchors)
    tf = {g: tail_by_g_cap(fl, g, CAP) for g in DIVS}
    data = row_profiles_fast(rows, anchors, fl)
    @lru_cache(None)
    def mass(t):
        counts = [0] * t[0]
        for s, v in zip(labels(t), w0):
            counts[s] += v
        return F(max(counts), D)
    upper = {g: max(g * mass(t) for t in TYPES[g]) * tf[g] * tail_mult for g in DIVS}
    tails = [max(upper.values()), upper[1], max(upper.values())]
    max_t = max(tails)

    # Sort each block once with tails inserted; find max N where worst < 1
    base_pool = [[] for _ in range(3)]
    for b, t, c in data:
        base_pool[b].append(ceil_weight(c * mass(t)))
    for b in range(3):
        base_pool[b].sort(reverse=True)
    tail_int = [ceil_weight(z) for z in tails]

    # Build prefix up to N_hi = 2200 merging tail_int into sorted list
    def make_prefix(n_hi):
        pref = []
        for b in range(3):
            lst = base_pool[b]
            ti = tail_int[b]
            p = [0]
            idx = 0
            for _ in range(n_hi):
                if idx < len(lst) and lst[idx] >= ti:
                    p.append(p[-1] + lst[idx])
                    idx += 1
                else:
                    p.append(p[-1] + ti)
            pref.append(p)
        return pref

    N_hi = 2200
    pref = make_prefix(N_hi)
    # Binary search largest N with worst(pref, N) < SCALE**2
    lo, hi = 1200, N_hi
    lim = SCALE**2
    while lo < hi:
        mid = (lo + hi + 1) // 2
        val, alloc = worst(pref, mid)
        if val < lim:
            lo = mid
        else:
            hi = mid - 1
    val, alloc = worst(pref, lo)
    return lo, F(val, lim), alloc, max_t, tf

if __name__ == '__main__':
    rows = load_pool('/tmp/track7/data/order60000_pool.txt')
    measures = json.loads(CERTIFICATE.read_text())['weights']
    reps = orbit_representatives(rows)
    w0, rep0 = measures[0], reps[0]
    print(f"Loaded {len(rows)} primes, rep0={rep0}, CAP={CAP}")

    results = []
    for sp in (24, 26, 28, 30, 32, 35, 38, 40, 42, 45):
        for lc in (10, 15, 20, 25, 30, 35, 40, 50):
            anchors = pick(rows, small_pct=sp, large_count=lc)
            n_anc = sum(map(len, anchors.values()))
            max_N, bval, alloc, max_t, tf = eval_rep0_max_N(rows, anchors, w0, rep0)
            results.append((max_N, sp, lc, len(anchors), n_anc, float(bval), float(max_t), alloc))
            print(f"sp={sp:2d} lc={lc:2d}: coords={len(anchors):4d} anc={n_anc:4d} "
                  f"max_N={max_N} (|P|>={max_N+1}) b={float(bval):.8f} max_tail={float(max_t):.3e} alloc={alloc}",
                  flush=True)
    best = max(results)
    print("\nBEST (Pure rep0):", best)
