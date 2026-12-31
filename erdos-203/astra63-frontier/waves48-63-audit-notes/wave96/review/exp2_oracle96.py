#!/usr/bin/env python3
"""Independent Farkas oracle, ordinary mathematical inputs only.
Usage: python -BO exp2_oracle96.py ../incoming
"""
import itertools
import json
import math
import random
import sys
from fractions import Fraction as Q
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import w96_exp2_lp_farkas_dual_verifier as mod

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def integerize(row):
    # row includes right-hand side; exact positive denominator multiplier.
    denominator = math.lcm(*(x.denominator for x in row))
    return [x.numerator * (denominator // x.denominator) for x in row]

def check_dual(A, b, y):
    # independently use integer constraints by clearing denominators.
    rows = [integerize(a + [rhs]) for a, rhs in zip(A, b)]
    # Adjust multiplier to compensate positive row scaling.
    adjusted = [yi / math.lcm(*(x.denominator for x in a + [rhs])) for a, rhs, yi in zip(A,b,y)]
    yi_int = integerize(adjusted)
    return min(yi_int) >= 0 and min(sum(yi*rj for yi, rj in zip(yi_int,col)) for col in list(zip(*rows))[:-1]) >= 0 and sum(yi*r[-1] for yi,r in zip(yi_int,rows)) < 0

def primal_feasible(A, b):
    """Integer Fourier-Motzkin elimination for at most two variables."""
    dimension = len(A[0])
    rows = [integerize(a + [rhs]) for a,rhs in zip(A,b)]
    rows += [[-int(i == j) for j in range(dimension)] + [0] for i in range(dimension)]
    for step in range(dimension):
        positive = [r for r in rows if r[0] > 0]
        negative = [r for r in rows if r[0] < 0]
        new_rows = [r[1:] for r in rows if r[0] == 0]
        for p in positive:
            for n in negative:
                new_rows.append([(-n[0])*pj+p[0]*nj for pj,nj in zip(p[1:],n[1:])])
        rows = new_rows
    return all(r[0] >= 0 for r in rows)

def check(A,b,y):
    payload = {"certificate_id":"99","A":[list(map(str,a)) for a in A],"b":list(map(str,b)),"y":list(map(str,y))}
    out = mod.verify_farkas_certificate(payload)
    expected = check_dual(A,b,y)
    require((out["status"]=="PASS") == expected, "dual mismatch")
    require(out["model_equivalence_certified"] is False,"misleading equivalence")
    feasible = primal_feasible(A,b)
    require(not (expected and feasible), "dual contradicts feasible primal")
    return expected, feasible

values = list(map(Q, ["-2","-1/2","0","1/2","2"]))
n = positives = feasible_count = 0
for a1,a2,b1,b2,y1,y2 in itertools.product(values, repeat=6):
    p,f = check([[a1],[a2]],[b1,b2],[y1,y2])
    n+=1; positives+=int(p); feasible_count+=int(f)
print(json.dumps({"one_variable_cases": n,"valid_duals":positives,"feasible_primals":feasible_count,"mismatches":0}))
rng=random.Random(96); n = positives = feasible_count = 0
for _ in range(6000):
    A = [[rng.choice(values) for _ in range(2)] for _ in range(3)]
    b = [rng.choice(values) for _ in range(3)]
    y = [rng.choice(values) for _ in range(3)]
    p,f=check(A,b,y); n+=1; positives+=int(p); feasible_count+=int(f)
print(json.dumps({"two_variable_cases": n,"valid_duals":positives,"feasible_primals":feasible_count,"mismatches":0}))
# Boundary semantics: x >= 0 is required. A=[1], b=[-1] is infeasible
# on nonnegative x but feasible on unrestricted x=-1.
require(check([[Q(1)]],[Q(-1)],[Q(1)]) == (True,False),"domain example")
