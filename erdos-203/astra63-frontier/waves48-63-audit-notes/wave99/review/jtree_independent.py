#!/usr/bin/env python3
"""Independent mathematical verification of wave99 overlap bounds. Usage: PYTHONPATH=<incoming> python -B jtree_independent.py"""
import collections
import copy
import itertools
import json
import math
import random
import sys
from pathlib import Path
import w99_jtree_overlap_dp as jt
import w99_m1_arithmetic_freeze as m1

def masks(points,p):
    d = dict()
    for i,(a,b) in enumerate(points):
        r= -pow((pow(2,a,p)*pow(3,b,p))%p,-1,p)%p
        d[r]=d.get(r,0)|(1<<i)
    d[0]=0
    return d

def redundancy(primes, choice, bins, b):
    ss=[bins[p].get(choice[p],0) for p in b]
    u=0
    for s in ss: u|=s
    return sum(s.bit_count() for s in ss)-u.bit_count()

def brute(points,primes,bags,edges):
    bins={p:masks(points,p) for p in primes}
    H=sum(max(m.bit_count() for m in bins[p].values()) for p in primes)
    sep=[set(bags[a])&set(bags[b]) for a,b in edges]
    low=H+len(points)+1; max_union=0
    for vals in itertools.product(*[range(p) for p in primes]):
        choice=dict(zip(primes,vals))
        ss=[bins[p].get(r,0) for p,r in zip(primes,vals)]
        D=H-sum(s.bit_count() for s in ss)
        C=sum(redundancy(primes,choice,bins,b) for b in bags)-sum(redundancy(primes,choice,bins,b) for b in sep)
        low=min(low,D+C)
        union=0
        for m in ss: union |= m
        if D+C>H-union.bit_count():
            raise RuntimeError("Invalid pointwise bound")
        max_union=max(max_union,union.bit_count())
    return H,low,max_union

def fan_oracle(points, primes, fixed=(5,7)):
    bins={p:masks(points,p) for p in primes}
    Hs={p:max(m.bit_count() for m in bins[p].values()) for p in primes}
    a,b=fixed
    lo=math.inf
    for A in bins[a].values():
        for B in bins[b].values():
            union=A|B
            # D_a+D_b+overlap(a,b), plus leaves (triple redundancy minus pair overlap).
            val=Hs[a]+Hs[b]-union.bit_count()
            for p in primes:
                if p in fixed: continue
                val+=Hs[p]-max((m&~union).bit_count() for m in bins[p].values())
            lo=min(lo,val)
    return sum(Hs.values()),lo

def check_small():
    rng=random.Random(20261231)
    p=[5,7,11,13]
    templates=[([[5,7,11],[7,11,13]],[(0,1)]),([[5,7,11],[11,13]],[(0,1)]),
        ([[5,7],[7,11],[11,13]],[(0,1),(1,2)]),([[5,7],[11,13]],[]),
        ([[5,7],[5,11],[5,13]],[(0,1),(0,2)]),([[5],[7],[11],[13],[]],[(0,4),(1,4),(2,4),(3,4)])]
    rows=[]
    for i in range(72):
        B,E=templates[i%len(templates)]
        pts=rng.sample(list(itertools.product(range(8),repeat=2)),rng.randrange(0,13))
        H,low,union=brute(pts,p,B,E)
        got=jt.solve_jtree_overlap_dp(pts,p,B,E)
        if (got["H"],got["min_cost"])!=(H,low): raise RuntimeError((i,H,low,got))
        rows.append({"i":i,"n":len(pts),"H":H,"min_cost":low,"maximum_union":union,"upper":H-low})
    return {"cases":len(rows),"assignments":len(rows)*math.prod(p),"rows":rows}

def check_fan():
    out={}
    for L in [55440,65520]:
        records=m1.build_frozen_arithmetic(L)["prime_records"]
        p=[r["p"] for r in records]
        g=math.gcd((1<<L)-1,3**L-1)
        if math.prod(r["p"]**r["valuation"] for r in records)!=g: raise RuntimeError("GCD mismatch")
        if not all(all(r["p"]%d for d in range(2,math.isqrt(r["p"])+1)) for r in records): raise RuntimeError("composite prime")
        b=[[5,7,x] for x in p if x not in (5,7)]
        e=[(0,i) for i in range(1,len(b))]
        out[L]={}
        for n in [100,400]:
            s=math.isqrt(n)+1
            pts=[(k//s,k%s) for k in range(n)]
            H,low=fan_oracle(pts,p)
            got=jt.solve_jtree_overlap_dp(pts,p,b,e)
            if (H,low)!=(got["H"],got["min_cost"]): raise RuntimeError((L,n,H,low,got))
            out[L][str(n)]={"H":H,"min_cost":low,"gap":H-n-low,"strict_unsat":low>H-n}
        pts=[(k//11,k%11) for k in range(100)]
        a=brute(pts,[5,7,13],[[5,7],[5,13]],[(0,1)])
        t=brute(pts,[5,7,13],[[5,7,13]],[])
        out[L]["local_5_7_13"]={"forest":a[:2],"triple":t[:2]}
    return out

def check_receipt():
    pts=[(0,0),(0,1),(1,0),(1,1),(1,2),(2,0),(2,1),(3,0),(3,1)]
    cert=jt.build_jtree_certificate(36,pts,[[5,7,13],[19],[37],[73]],[])
    ok=jt.verify_jtree_certificate(cert)
    if not ok[0]: raise RuntimeError(ok)
    # Receipt completeness checks, not challenges to proved inequality.
    bad=[]
    for k,v in [("H_minus_n",123),("witness_r",{}),("separators",None),("unexpected_field","test"),("H",float(cert["H"]))]:
        c=copy.deepcopy(cert); c[k]=v
        c["cert_sha256"]=jt.canonical_sha256({k:v for k,v in c.items() if k!="cert_sha256"})
        bad.append({"field":k,"result":jt.verify_jtree_certificate(c)})
    return {"original":{"H":cert["H"],"n":cert["n"],"min_cost":cert["min_cost"],"strict_unsat":cert["strict_unsat"]},"checks":bad}

def main():
    out={"small":check_small(),"fan":check_fan(),"receipt":check_receipt()}
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=="__main__":main()
