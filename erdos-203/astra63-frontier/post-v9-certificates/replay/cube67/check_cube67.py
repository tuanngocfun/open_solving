"""Compose the q=67 certificate with the sealed cube stage ledger."""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import importlib
import json
import os
import re
import sys

here = Path.cwd()
parent = Path(sys.argv[1]).resolve()
scale = 10**16
raw = Path("schedule.tsv").read_bytes()
assert sha256(raw).hexdigest() == "e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f"
schedule = dict(tuple(map(int, line.split())) for line in raw.splitlines())

# Recompute the already-verified stage-61 ledger from its frozen logs.
try:
    sys.path.insert(0, str(parent))
    os.chdir(parent)
    baselines = importlib.import_module("check_deep_ledger")
    base = baselines.budgets[61]
finally:
    os.chdir(here)
q29 = (parent / "joint_finite.log").read_text().splitlines()
rows = [tuple(map(int, line.split())) for line in q29[:-1]]
assert [q for q, _, _, _ in rows] == [5, 7, 11, 13, 17, 19, 23, 29]
assert all(old - new == gain >= 0 for _, old, new, gain in rows)
low_gain = sum(gain for _, _, _, gain in rows)
assert low_gain == 32489507793984 and q29[-1] == f"credit {low_gain}"
q61 = [json.loads(line) for line in (parent / "stage_gain.log").read_text().splitlines()
       if line.startswith('{"q"')]
middle = [c for c in q61 if 31 <= c["q"] <= 61]
assert [c["q"] for c in middle] == [31, 37, 41, 43, 47, 53, 59, 61]
assert all(c["D"] == 4_000_000 and int(c["old_ceil"]) >= int(c["new_ceil"]) for c in middle)
mid_gain = sum(int(c["old_ceil"]) - int(c["new_ceil"]) for c in middle)
assert mid_gain == 1830966112011
reserve61 = base + F(low_gain + mid_gain, scale)
assert reserve61 == F(12494181618440947363363, 2834352000000000000000000)

def finite(name, rows):
    m = re.fullmatch(
        r'q=67 old=(\d+) new=(\d+) ordered_pairs=(\d+) finite_upper_scaled=(\d+)',
        Path(name).read_text().strip())
    assert m
    old, new, pairs, upper = map(int, m.groups())
    assert [old, new] == rows and pairs == new**2 + 2 * old * new
    return upper

analytic = json.loads(Path("cube67_analytic.log").read_text())
assert analytic["D"] == 128_000_000 and analytic["q"] == 67
assert analytic["alive"] == [5087, 2194]
assert analytic["buckets"] == 59637 and int(analytic["scale"]) == 10**18
whole = finite("cube67_finite.log", analytic["alive"])
assert whole == 2857263125552
assert int(analytic["charged"]) == 3329690778596147
charge = F(whole, scale) + F(int(analytic["charged"]), 10**18)

sub = json.loads(Path("cube67_subcensus.log").read_text())
assert sub["q"] == 67 and sub["D"] == 4_000_000
assert [sub["old"], sub["ex"]] == [817, 275]
subset = finite("cube67_finite4M.log", [sub["old"], sub["ex"]])
assert subset == int(sub["old_ceil"]) == 2652823546068
assert int(sub["new_ceil"]) == 2561464652179
credit = F(subset - int(sub["new_ceil"]), scale)
reserve = reserve61 - charge + credit

# Independent simpler two-anchor outside cap. Remaining r-adic distortion
# uses unconditional worst-case reference-deletion factors at 7, 11, 23.
def cap(q):
    return F(100, 100 - schedule.get(q, 30)) * (F(q, q - 1) if q in (7, 11, 23) else 1)

assert all(cap(q)**4 <= q for q in schedule)
assert F(10, 7)**4 < 5
limit = 65536
prime = bytearray(b'\1') * (24 * limit + 2)
prime[0] = prime[1] = 0
for p in range(2, isqrt(len(prime) - 1) + 1):
    if prime[p]:
        prime[p*p::p] = b'\0' * len(prime[p*p::p])

def factor(n):
    fs = []
    for q in range(2, isqrt(n) + 1):
        if n % q == 0:
            fs.append(q)
            while n % q == 0:
                n //= q
    return fs + [n] if n > 1 else fs

rows = []
for n in range(1, limit + 1):
    p, e = 24*n + 1, 12*n
    if not prime[p]:
        continue
    factors = factor(e)
    if max(factors) <= 67 or any(pow(g, e, p) != 1 for g in (2, 3)):
        continue
    if any(all(pow(g, e//q, p) == 1 for g in (2, 3)) for q in factors):
        continue
    # At mod 2 the p=5 anchor has slope [1:1]. If parallel there,
    # the p=17 anchor at [0:1] yields the alternative 1/16 cut.
    k = F(15, 16) if pow(2, e//2, p) == pow(3, e//2, p) else F(3, 4)
    w = F(3, 4*e) * k
    for q in factors:
        if q >= 5:
            w *= cap(q)
    rows.append((w, p, max(factors)))

rows.sort(reverse=True)
top = rows[0]
assert top == (F(25, 31536), 1753, 73)
assert (16*top[0])**4*(limit + 1)**3 > 1
assert reserve61 - charge < top[0] < reserve
# This is a floor on the same positive finite majorant, not on the true
# probability. No stage beyond 67 is charged in the theorem.
following = [c for c in q61 if 67 < c["q"] <= 107]
assert [c["q"] for c in following] == [71, 73, 79, 83, 89, 97, 101, 103, 107]
assert all(c["D"] == 4_000_000 and 0 <= int(c["new_floor"]) <= int(c["new_ceil"])
           for c in following)
floor103 = F(sum(int(c["new_floor"]) for c in following[:-1]), scale)
floor107 = F(sum(int(c["new_floor"]) for c in following), scale)
assert floor103 == F(8167454107228, scale) > reserve
assert floor107 == F(8651827723791, scale) > reserve + F(whole - subset, scale)
print("q=67 total charge", charge)
print("q=67 replacement credit", credit)
print("q=67 available reserve", reserve)
print("largest outsider cap", *top)
print("margin for at most one outsider", reserve - top[0])
print("cube hybrid index <=2: at least 2 distinct even-order index-2 primes with P+(e)>67")
print("fixed-score D<=4M finite floor through 103", floor103)
print("fixed-score D<=4M finite floor through 107", floor107)
