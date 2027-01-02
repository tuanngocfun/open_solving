"""Finite covering sanity oracle (mathematical arithmetic only)."""
import ast
import copy
import itertools
import json
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import w100_compact_amo_binder as binder

def factor(L):
    g = math.gcd(2**L-1, 3**L-1)
    p=2
    factors=[]
    while p*p<=g:
        if g%p == 0:
            factors.append(p)
            while g%p==0:g//=p
        p+=1
    if g>1:factors.append(g)
    return factors

def maximum_union(L, pts):
    ps=factor(L)
    reachable={0}
    for p in ps:
        bins={}
        for k,(a,b) in enumerate(pts):
            r=-pow((2**a*3**b)%p,-1,p)%p
            bins[r]=bins.get(r,0)|(1<<k)
        reachable={x|y for x in reachable for y in [0,*bins.values()]}
    return max(x.bit_count() for x in reachable)

def check_witness(L,pts,m):
    return all(any((m*2**a*3**b+1)%p==0 for p in factor(L)) for a,b in pts)

def require(x, msg):
    if not x: raise ValueError(msg)

def main():
    periods=(1,2,3,5,6,8,12,15,24,36,48)
    rng=random.Random(203100)
    sets=[[],[(0,0)],[(0,0),(0,1)],[(0,0),(1,0),(2,0)],[(a,b) for a in range(2) for b in range(2)],
          [(0,0),(1,0),(0,1),(2,0)],[(a,b) for a in range(3) for b in range(3)]]
    for i in range(6):sets.append(sorted(rng.sample(list(itertools.product(range(4),repeat=2)),rng.randint(2,8))))
    decisions={'SAT':0,'UNSAT':0}
    for L,pts,enc in itertools.product(periods,sets,binder.SUPPORTED_ENCODINGS):
        expected='SAT' if maximum_union(L,pts)==len(pts) else 'UNSAT'
        bundle=binder.build_signed_bundle_v2(L,pts,enc)
        result=binder.verify_bound_bundle_v3(bundle)
        require(result['status']=='PASS' and expected==result['result'],(L,pts,enc,expected,result))
        if expected=='SAT':
            require(check_witness(L,pts,bundle['sat_witness']['m']),('invalid witness',L,pts))
        decisions[expected]+=1
    cores=[]
    for L,pts in binder.VERIFIED_MINIMAL_UNSAT_CORES.items():
        require(maximum_union(L,pts)<len(pts),('core not UNSAT',L))
        for pt in pts:
            rest=[x for x in pts if x!=pt]
            m=binder.VERIFIED_DELETION_WITNESSES[L][pt]
            require(maximum_union(L,rest)==len(rest) and check_witness(L,rest,m) and not check_witness(L,[pt],m),(L,pt,m))
        for enc in binder.SUPPORTED_ENCODINGS:
            b=binder.build_signed_bundle_v2(L,pts,enc,True,binder.VERIFIED_DELETION_WITNESSES[L])
            require(binder.verify_bound_bundle_v3(b)['status']=='PASS',(L,enc))
        cores.append(dict(L=L,points=len(pts),max_cover=maximum_union(L,pts),deletions=len(pts)))
    print(json.dumps({'finite_decisions':decisions,'minimal_cases':cores,'minimality_receipts':30,'status':'PASS'},sort_keys=True,indent=2))
if __name__=='__main__':main()
