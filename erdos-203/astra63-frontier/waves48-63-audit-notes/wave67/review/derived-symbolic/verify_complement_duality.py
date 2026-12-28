#!/usr/bin/env python3
"""Independent verification of exact complement duality for local H3 sharp grids.

Only standard library. Default input is the adjacent original Wave 67 package.
Tests are direct finite-field incidences, without reciprocal moments or solver.
"""
import itertools
import json
from pathlib import Path
import sys


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def dual(q, m, sets):
    A, B, C, D = map(set, sets)
    F = set(range(q))
    inverse = pow(m, -1, q)
    return (
        F - C,
        {(-inverse*x) % q for x in F-D},
        {((m-1)*inverse*x) % q for x in F-A},
        {(-(m-1)*x) % q for x in F-B},
    )


def covers(q, m, sets):
    A, B, C, D = map(set, sets)
    return all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B)


def scale(q, r, sets):
    return tuple({r*x % q for x in S} for S in sets)


def v2(q, sets):
    return tuple((sum(x*x for x in S)*pow(2, -1, q)*sign) % q
                 for S, sign in zip(sets, (1,1,-1,-1)))


def key(sets):
    return tuple(tuple(sorted(S)) for S in sets)


def orbit(q, sets):
    return {key(scale(q, r, sets)) for r in range(1, q)}


def verify_sample(q, m, sets):
    sets = tuple(map(set, sets))
    check(covers(q, m, sets), "source is not cover")
    T = dual(q, m, sets)
    check(covers(q, m, T), "dual not cover")
    check(all(sum(s)%q == 0 for s in sets+T), "not normalized")
    lam = ((m-1)*pow(m, -1, q)) % q
    check(dual(q, m, T) == scale(q, lam, sets), "T squared disagrees")
    check(len(orbit(q, sets)) == len(orbit(q, T)), "orbit sizes differ")
    A2,B2,C2,D2 = v2(q, sets)
    expect_v2 = (C2, pow(m,-2,q)*D2 % q, lam*lam*A2 % q, (m-1)**2*B2 % q)
    check(v2(q,T)==expect_v2, "moment transform differs")
    return tuple(map(len, T)), len(orbit(q,T)), key(T)


def exhaustive_small(q):
    """All nonempty proper sets, sharp cardinalities, every allowed slope."""
    subsets = {k: [set(x) for x in itertools.combinations(range(q), k)]
                for k in range(1,q)}
    n = 0
    for m in range(2,q):
        for a,b,c,d in itertools.product(range(1,q),repeat=4):
            if c+d != a+b-2:
                continue
            for sets in itertools.product(*(subsets[k] for k in (a,b,c,d))):
                T = dual(q,m,sets)
                check(covers(q,m,sets)==covers(q,m,T),"duality failed")
                n += 1
    return n


def main():
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"unpack/01_h3_reciprocal_9_candidates/h3_all10_reciprocal_summary.json"
    rows = json.loads(path.read_text())["candidates"]
    lookup = {(r["q"], r["m"], tuple(r["tuple"])):r for r in rows}
    cases = 0
    for r in rows:
        if r["status"]!="SURVIVES":
            continue
        q,m = r["q"],r["m"]
        t, o, witness = verify_sample(q,m,r["sample_cover"])
        counterpart=lookup.get((q,m,t))
        if counterpart is not None:
            check(r["full_normalized_covers"] == counterpart["full_normalized_covers"], "reported counts inconsistent")
            check(r["orbit_sizes"] == counterpart["orbit_sizes"], "reported orbit sizes inconsistent")
        print(f"Row {r['row']} q={q} m={m} shape={r['tuple']} dual_shape={t} partner={counterpart['row'] if counterpart else 'not in census'} sample_orbit_size={o} dual={witness}")
        cases += 1
    check(cases==5,"unexpected number of source samples")
    print("5/5 sample covers, complement-duality, zero sums, dilation, and v2 checked.")
    print(f"Exhaustive q=5 direct sharp-grid duality checks: {exhaustive_small(5)} PASS")


if __name__=="__main__":
    main()
