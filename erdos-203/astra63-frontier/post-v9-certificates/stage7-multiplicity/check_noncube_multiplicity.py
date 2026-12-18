#!/usr/bin/env python3
"""Replay the corrected noncube stage-7 tail and outsider ranks (stdlib only).

Usage: python3 -B -S check_noncube_multiplicity.py PATH/TO/stage7-addendum/replay
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path
import sys

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
root = Path(sys.argv[1]).resolve()
# Also replay the adjacent correction in full, rather than hard-coding its cap.
erratum = run_path(str(Path(__file__).resolve().parents[2] / "stage7-addendum/erratum/check_puncture_erratum.py"))
old = erratum["old"]
check = erratum["check"]
prime = erratum["prime"]

def powers(r, D):
    m = 1
    while m <= D:
        yield m
        m *= r

def projected_form(p, e, q, m):
    x, y = pow(2, e // m, p), pow(3, e // m, p)
    swap = pow(x, m // q, p) == 1
    if swap:
        x, y = y, x
    check(pow(x, m // q, p) != 1, "imprimitive projection")
    s = next(i for i in range(m) if pow(x, i, p) == y)
    return (m, s, swap)

def direction(p, e, r):
    return old.direction(projected_form(p, e, r, r), r)

def genuine(p, e, support):
    return (prime(p) and all(pow(g, e, p) == 1 for g in (2, 3))
            and all(any(pow(g, e // r, p) != 1 for g in (2, 3)) for r in support))

def retained(p, e, a, b):
    A = () if a == 1 else (projected_form(p, e, 2, min(16, a)),)
    B = () if b == 1 else (projected_form(p, e, 3, min(9, b)),)
    return old.retained(A, B)

def ref7(p, e, c):
    if direction(p, e, 7) != 2:
        return F(1)
    trigger = F(1, 4) if c == 1 else F(1) if direction(p, e, 5) == 1 else F(1, 5)
    return 1 + trigger / 6

raw = F(11, 8)*F(5, 4)*F(1, 6) + F(1, 4)*F(5, 4)*F(1, 6) + F(5, 24)*F(7, 48)
coarse = F(5, 4)*F(7, 6)*F(100, 81)
D = 4_000_000
remaining, extended = raw, F()
seen = set()
counts = [0] * 3
for a, b, c, d in product(*(powers(r, D) for r in (2, 3, 5, 7))):
    e = a*b*c*d
    if d == 1 or e > D:
        continue
    indices = []
    if a >= 2 and (a < 8 or b == 1):
        indices.append((0, 1))
    if a >= 4 and b >= 3:
        indices.append((1, 2))
    if a == b == 1 and c % 12 == 5 and d % 12 == 7:
        indices.append((2, 2))
    for kind, index in indices:
        check((index, e) not in seen, "duplicate raw order")
        seen.add((index, e))
        remaining -= F(1, e)
        if e <= 50_000:
            continue
        p = index*e + 1
        support = tuple(r for r, s in zip((2, 3, 5, 7), (a, b, c, d)) if s > 1)
        if not genuine(p, e, support):
            continue
        counts[kind] += 1
        f5 = F(5, 4) if c > 1 else F(1)
        extended += F(100, 81*e)*f5*ref7(p, e, c)*retained(p, e, a, b)

check(len(seen) == 1041 and sum(counts) == 132 and remaining > 0, "tail census")
new_tail = extended + coarse*remaining
check(new_tail == F(16266695298428676637, 23233053165160366080000), "new tail")
total = erratum["new_total"] - erratum["tail"] + new_tail
check(total == F(9375477282023414047841611938557, 9429919650165798000000000000000),
      "new total")
reserve = 1-total

schedule = root/"baseline/odd-index-two/schedule.tsv"
check(sha256(schedule.read_bytes()).hexdigest() ==
      "e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f",
      "schedule hash")
sch = dict(tuple(map(int, line.split())) for line in schedule.read_text().splitlines())
lams = {r: F(100, 100-d) for r, d in sch.items()}
s23, s47 = direction(23, 11, 11), direction(47, 23, 23)
check(direction(71, 35, 5) == 1 and direction(71, 35, 7) == 2, "trigger slopes")
worst = {r: x*(F(r, r-1) if r in (7, 11, 23) else 1) for r, x in lams.items()}
unlisted = F(10, 7)
check(all(v**4 <= r for r, v in worst.items()) and unlisted**4 < 5,
      "unseen rank envelope")

N = 4096
rank = []
for n in range(11, N+1):
    p, e = 24*n+1, 12*n
    fac = old.factors(e)
    if max(fac) < 11 or not genuine(p, e, fac):
        continue
    f = prod(lams.get(r, unlisted) for r in fac if r >= 5)
    if 7 in fac:
        f *= ref7(p, e, fac.get(5, 1))
    for r, erased_slope in ((11, s23), (23, s47)):
        if r in fac and direction(p, e, r) == erased_slope:
            f *= F(r, r-1)
    rank.append((f*retained(p, e, fac[2], fac[3])/e, p))

rank.sort(reverse=True)
check(len(rank) == 731 and rank[0] == (F(25, 4536), 313), "maximum outsider")
restricted = [(w, p) for w, p in rank if p not in (313, 409, 457)]
check([p for _, p in restricted[:3]] == [1129, 1033, 1321], "restricted top three")
a, b = rank[0][0], sum(w for w, _ in restricted[:3])
threshold = restricted[2][0]
check(12**4*(N+1)**3*threshold**4 > 1, "unseen ranking")
check(max(a, b) < reserve, "strict exclusion")

print("extension orders / new primes by family", len(seen), counts)
print("extended finite tail", extended)
print("extension remainder", coarse*remaining)
print("extended total tail", new_tail)
print("corrected stage-7 baseline bound", total)
print("ranked outsider rows", len(rank))
print("top outsider (weight, prime)", rank[0])
print("three largest after excluding 313, 409, 457", restricted[:3])
print("reserve", reserve)
print("slack with at most one outsider", reserve-a)
print("slack with at most three outsiders after three exclusions", reserve-b)
