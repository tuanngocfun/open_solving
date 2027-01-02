#!/usr/bin/env python3
"""Independent exact oracle: run with path to W96 input as argv[1]."""
import collections
from fractions import Fraction
import math
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import w96_exp3_bbmst_2d_prototype as m

def orbit(b,p):
    x=b%p
    out=[1]
    while x!=1:
        if len(out)>=p: raise ValueError("nonunit orbit")
        out.append(x)
        x=(x*b)%p
    return out

def need(c,msg):
    if not c: raise RuntimeError(msg)

primes=[p for p in range(5,10001) if all(p%d for d in range(2,math.isqrt(p)+1))]
ordchecks=0
gridchecks=0
diagchecks=0
gpair=0
strict_exceeds=0
diag_concentration=0
for p in primes:
    a,b=orbit(2,p),orbit(3,p)
    L=math.lcm(len(a),len(b))
    report=m.evaluate_bbmst_2d_density([p])
    need(report['status']=="PASS" and report['proof_certified'] is False and report['domain_certified'] is False, p)
    r=report['records'][0]
    need((r['ord2'],r['ord3'],r['joint_order'])==(len(a),len(b),L),p)
    ordchecks+=2
    need(Fraction(r['subgroup_density'])==Fraction(1,L) and Fraction(r['naive_density'])==Fraction(1,p-1),p)
    strict_exceeds+=L<p-1
    diagonal=collections.Counter((a[t%len(a)]*b[t%len(b)])%p for t in range(L))
    d6=len(orbit(6,p))
    need(len(diagonal)==d6 and set(diagonal.values())=={L//d6},p)
    diagchecks+=1
    diag_concentration+=d6<L
    if p<=199:
        h=collections.Counter((x*y)%p for x in a for y in b)
        need(len(h)==L and set(h.values())=={len(a)*len(b)//L},p)
        gpair+=len(a)*len(b)
        # every target, including outside the generated subgroup; also actual p-1 square
        f=collections.Counter((a[x%len(a)]*b[y%len(b)])%p for x in range(L) for y in range(L))
        need(set(f.values())=={L} and len(f)==L,p)
        need(all(Fraction(f[v],L*L)==(Fraction(1,L) if v in h else 0) for v in range(1,p)),p)
        gridchecks+=L*L

bad=[[],(),[True],[False],[2],[3],[4],[9],[-11],[10001],[7,7],[7.0],['7'],None,[7]*257,[7,False]]
for case in bad:
    need(m.evaluate_bbmst_2d_density(case)['status']=='FAIL',case)
# Aggregate exactness for disjoint and non-disjoint (sum, never union).
r=m.evaluate_bbmst_2d_density(primes[:256])
need(Fraction(r['total_subgroup_density'])==sum(Fraction(1,math.lcm(len(orbit(2,p)),len(orbit(3,p)))) for p in primes[:256]),"aggregate")
need(Fraction(r['total_naive_density'])==sum(Fraction(1,p-1) for p in primes[:256]),"aggregate")
q23=m.evaluate_bbmst_2d_density([23]);q5=m.check_p5_diagonal_counterexample()
print(json.dumps(dict(primes=len(primes),order_checks=ordchecks,exact_full_grid_points=gridchecks,independent_orbit_pairs=gpair,diagonals_checked=diagchecks,non_full_subgroups=strict_exceeds,diagonals_more_concentrated=diag_concentration,invalid_controls=len(bad),q23=q23,q5=q5,status='SCOPED_PASS'),indent=2,sort_keys=True))
