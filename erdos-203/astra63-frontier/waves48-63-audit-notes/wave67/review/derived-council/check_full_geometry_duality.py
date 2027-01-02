#!/usr/bin/env python3
"""Check independent direct C++ cover list: all 552, both complement partners, v2!=0.

Usage: python3 -B -O check_full_geometry_duality.py small_geometry.log
"""
import sys
from collections import defaultdict, Counter

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def roots(mask,q):
    need(0<=mask<(1<<q),'mask out of range')
    return tuple(x for x in range(q) if (mask>>x)&1)

def dual(sets,q):
    A,B,C,D=sets
    F=set(range(q))
    return (tuple(sorted(F-set(C))),tuple(sorted((-x)%q for x in B)),tuple(sorted(F-set(A))),D)

def orbit(sets,q):
    return {tuple(tuple(sorted((lam*x)%q for x in S)) for S in sets) for lam in range(1,q)}

def valid(sets,q,m):
    A,B,C,D=sets
    return all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B)

def main(filename):
    expected={(13,2,4,11,7,6):6,(17,9,6,11,9,6):120,(17,9,8,11,11,6):120,
              (19,10,8,11,9,8):153,(19,10,10,11,11,8):153}
    groups=defaultdict(set)
    points=0
    with open(filename) as f:
        for line in f:
            if not line.startswith('cover '): continue
            q,m,a,b,c,d,*masks=map(int,line.split()[1:])
            need(len(masks)==4,'bad mask shape')
            sets=tuple(roots(mask,q) for mask in masks)
            need(tuple(map(len,sets))==(a,b,c,d),'bad cardinality')
            need(all(sum(S)%q==0 for S in sets),'not centered')
            need(valid(sets,q,m),'not cover')
            need(any(sum(x*x for x in S)%q for S in sets),'unexpected v2=0')
            k=(q,m,a,b,c,d)
            need(sets not in groups[k],'duplicate enumerated cover')
            groups[k].add(sets)
            points+=a*b
    need({k:len(v) for k,v in groups.items()}==expected,'bad cover counts')
    for k,ss in sorted(groups.items()):
        q,m,a,b,c,d=k
        pending=set(ss)
        os=[]
        while pending:
            orb=orbit(min(pending),q)
            need(orb<=pending,'incomplete dilation orbit')
            os.append(len(orb))
            pending-=orb
        target=(q,(1-m)%q,q-c,b,q-a,d)
        if target in groups:
            need({dual(S,q) for S in ss}==groups[target],'duality image != partner')
        print(f'{k}: covers={len(ss)}, orbits={dict(Counter(os))}, dual={target}, exact partner image={target in groups}')
    print(f'DIRECT CHECK PASS: {sum(expected.values())}/552 covers; {points} grid incidences; no v2=0; all four paired sets exactly equal')
if __name__=='__main__':
    need(len(sys.argv)==2,'usage: check_full_geometry_duality.py small_geometry.log')
    main(sys.argv[1])
