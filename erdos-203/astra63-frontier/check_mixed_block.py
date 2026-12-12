"""Exact arithmetic for the q=23, r=11 block; standard library, run without -O."""
import csv
from fractions import Fraction
from itertools import count
from math import gcd, isqrt
from pathlib import Path

def prime(p):
    return p >= 3 and p % 2 and all(p % d for d in range(3, isqrt(p) + 1, 2))

def phi_direction(p, s):
    x, y = (pow(g, (p - 1) // s, p) for g in (2, 3))
    if x == y == 1:
        return None
    if x == 1:
        return s
    return next(z for z in range(s) if pow(x, z, p) == y)

def build():
    out, q_dirs, r_dirs = [], [0] * 24, [0] * 12
    for n in count(11, 12):
        if gcd(n, 5 * 11 * 23) != 1:
            continue
        p = 506 * n + 1
        if not prime(p):
            continue
        j, k = phi_direction(p, 23), phi_direction(p, 11)
        if j is None or k is None or q_dirs[j] == (1 if j == 23 else 21):
            continue
        assert (p - 1) % 253 == 0 and gcd((p - 1) // 506, 3 * 5 * 11 * 23) == 1
        # Both generators square: e_p < p-1. Confirm arithmetically.
        assert pow(2, (p - 1) // 2, p) == pow(3, (p - 1) // 2, p) == 1
        q_dirs[j] += 1
        r_dirs[k] += 1
        out.append(p)
        if len(out) == 328:
            return out, q_dirs, r_dirs

def main():
    primes, q_dirs, r_dirs = build()
    assert primes[:3] == [41999, 84503, 193799]
    assert primes[-1] == 13916519 and sum(primes) == 2260093856
    assert q_dirs == [16,11,17,15,13,15,21,9,7,17,12,11,17,9,15,16,16,18,12,15,18,15,12,1]
    assert r_dirs == [25,36,18,39,27,26,27,29,20,19,36,26]
    assert phi_direction(47, 23) == 19 and phi_direction(23, 11) == 8
    q_dirs[19] += 1
    assert max(q_dirs) < 23 and all(q_dirs) and all(r_dirs)
    q, r, a, b, c, t = 23, 11, 1, 1, len(primes), q_dirs[-1]
    B = (3*q+1)//2
    lhs, rhs = c+(B-q-1)*t, (B-a)*(r-b)
    assert (lhs,rhs)==(339,340)
    assert a+c//(r-b) >= q
    print(f"328 mixed exceptional primes + 23 and 47: {lhs} < {rhs} (integer fibre bound).")
    print("Both individual counts are 329; even the basic joint row-count bound does not peel.")
    f=Path(__file__).parent.parent/'combined-screen/data/primitive_two_exception_pass.csv'
    if f.exists():
        with f.open(newline="") as h:
            unresolved = [row for row in csv.DictReader(h) if row["excluded"]=="False"]
        cluster = {23,47,71}
        relevant = [row for row in unresolved if cluster & {int(row["p1"]), int(row["p2"])}]
        assert len(unresolved)==64 and len(relevant)==50
        for row in unresolved:
            if {int(row["p1"]),int(row["p2"])} <= cluster:
                assert Fraction(row["exact_upper"]) >= 1
        print("Baseline: 64 unresolved pairs, 50 incident to {23,47,71}.")
        print("New proof handles the cluster in its specified family, not these unrestricted pair cases.")
if __name__ == "__main__":
    main()
