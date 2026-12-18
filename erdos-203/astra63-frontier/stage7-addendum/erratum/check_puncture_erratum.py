#!/usr/bin/env python3
"""Replay the stage-7 mod-5 parallel-pair correction using the archived sources.

Usage: python3 -B -S check_puncture_erratum.py PATH/TO/stage7-addendum/replay
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import sys

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
root = Path(sys.argv[1]).resolve()
files = {
    root / "q11-499-local-pilot/q7_whole_finite.py":
        "2868a796dce7744fea6f814198685332fccbb6739292d6ff2a51752ef88d1308",
    root / "baseline/stages-five-seven/check_stage7_split.py":
        "e35311bd9eb6cd16190baf5b7006eaf05d950fe3af0093a588ad92515f2d7f18",
}

def check(condition, message):
    if not condition:
        raise SystemExit(message)

for path, digest in files.items():
    check(sha256(path.read_bytes()).hexdigest() == digest, f"unexpected source: {path}")
sys.path.insert(0, str(root / "q11-499-local-pilot"))
sys.argv[1] = str(root / "baseline")
from q7_whole_finite import density_5, exact, old  # noqa: E402

def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))

rows = []
for e in range(7, 50_001, 7):
    fs = old.factors(e)
    if max(fs) != 7:
        continue
    for h in (1, 2):
        p = h * e + 1
        if p == 71 or not prime(p) or any(pow(g, e, p) != 1 for g in (2, 3)):
            continue
        if any(all(pow(g, e // r, p) == 1 for g in (2, 3)) for r in fs):
            continue
        rows.append((p, e, old.row(p)))

check(len(rows) == 74, "census mismatch")
data = {p: (e, a) for p, e, a in rows}

# Genuine noncube fifth-power witness, with v_11(t)=1 and gcd(t,6)=1.
p, u, t = 701, 10501, 3589273831
e, A = data[p]
f, B = data[u]
check(e == p-1 and f == u-1 and t % 6 == 1 and t % 121 == 11, "witness type")
check(all(-pow(pow(t, 5, v), -1, v) % v == 6 for v in (p, u)), "witness targets")
check(A[5] == (25, 4, False) and B[5] == (125, 89, False), "witness slopes")
pts = [(x, y) for x, y in product(range(125), repeat=2)
       if old.form(A[5], x, y) == 5 and old.form(B[5], x, y) == 90]
check(len(pts) == 25 and {(x % 5, y % 5) for x, y in pts} == {(1, 1)},
      "witness projection")
check(F(len(pts), 125**2) == F(1, 625)
      and F(len(pts), 125**2 - 25**2) == F(1, 600), "witness mass")

before, after = F(), F()
affected = changed = 0
for (_, _, A), (_, _, B) in product(rows, repeat=2):
    T, U, V = (old.reduce_forms(A, B, r) for r in (2, 3, 5))
    S, W, X = (exact(r, A, B) for r in (2, 3, 5))
    g = F(7, 6) ** sum(old.direction(D[7], 7) == 2 for D in (A, B))
    h = F(19, 25) if (A[7][0] == B[7][0] == 7
                     and old.direction(A[7], 7) != old.direction(B[7], 7)) else F(1)
    raw = F(2500, 1539 * A[7][0] * B[7][0])

    def charge(t2, t3, t5):
        z = raw * old.retained(t2, t3)
        for m, _, _ in t2 + t3 + t5:
            z /= m
        if t5:
            z *= F(5, 4)
        return z * (h + (g-h) * density_5(t5))

    a, b = charge(T, U, V), charge(S, W, X)
    is_refined_parallel = len(X) == 2 and len(V) == 1
    if is_refined_parallel:
        check(density_5(X) == 1, "unexpected trigger cap")
        affected += 1
    earlier = min(a, b)
    repaired = min(a, b * (F(25, 24) if is_refined_parallel else 1))
    changed += repaired > earlier
    before += earlier
    after += repaired

check((affected, changed) == (50, 50), "affected ordered pairs")
check(before == F(127550203649153011837, 2288885978493576806400), "old finite value")
check(after == F(127552644473278979197, 2288885978493576806400), "new finite value")
check(after-before == F(154429369, 144816340354560), "exact repair increment")
start = F(84806890917763878598331, 85030560000000000000000)
head = F(693195529106311, 10**16)
give_back = F(1046042596855454209, 107291530241886412800)
tail = F(1246238322797, 261322719436800)
new_total = start - head + give_back + after + tail
check(new_total == F(16735725919890945145994023437643,
                     16764301600294752000000000000000) < 1, "final inequality")
print("witness", p, u, t, "projection (1,1); mass 1/625 -> 1/600")
print("affected ordered pairs", affected)
print("original finite", before)
print("repaired finite", after)
print("increase", after-before)
print("repaired hybrid bound", new_total)
print("slack", 1-new_total)
