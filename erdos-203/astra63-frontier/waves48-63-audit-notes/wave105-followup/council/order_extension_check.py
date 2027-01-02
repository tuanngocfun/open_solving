#!/usr/bin/env python3
"""Independent CRT peel, logarithmic quotient partitions, translation-reduced exhaustive fan inputs."""
import json, math, sys, collections
from fractions import Fraction
from itertools import product
from pathlib import Path

def factors(x):
    out=[]
    for q in range(2,math.isqrt(x)+1):
        if x%q==0:
            out.append(q)
            while x%q==0:x//=q
            if x==1:break
    if x>1:out.append(x)
    return out

def exact_support(rows,cap):
    ps={p:e for p,e in rows if e<=cap}
    if len(ps)!=sum(e<=cap for p,e in rows):raise ValueError("duplicate")
    for p,e in ps.items():
        if p<5 or any(p%q==0 for q in range(2,math.isqrt(p)+1)):raise ValueError("prime")
        if pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//q,p)==pow(3,e//q,p)==1 for q in factors(e)):raise ValueError("order")
    for e in range(1,cap+1):
        g=math.gcd(2**e-1,3**e-1)
        for p,o in ps.items():
            if e%o==0:
                if g%p:raise ValueError("missing expected")
                while g%p==0:g//=p
        if g!=1:raise ValueError("incomplete GCD")
    return ps

def peel(ps):
    ps=ps.copy();steps=[]
    while True:
        options=[]
        for q in sorted({q for e in ps.values() for q in factors(e)}):
            subset={p:e for p,e in ps.items() if e%q==0}
            def pp(e):
                r=1
                while e%q==0:r*=q;e//=q
                return r
            s=sum((Fraction(1,pp(e)) for e in subset.values()),Fraction())
            if s<1:options.append((q,s,subset))
        if not options:break
        q,s,sub=options[0]; steps.append([q,str(s),len(sub)])
        for p in sub:del ps[p]
    return ps,steps

def make_data(ps,M=60):
    P=math.lcm(M,*ps.values()); centers={5,7,11,13,31}
    group=collections.Counter(); cs={}
    for p,e in ps.items():
        # Find cyclic generator of <2,3>, then exact log residues.
        root=next(x for x in range(1,p) if pow(x,e,p)==1 and all(pow(x,e//q,p)!=1 for q in factors(e)))
        logs={}; y=1
        for k in range(e):logs[y]=k;y=y*root%p
        a,b=logs[2],logs[3];d=math.gcd(M,e)
        parts=[[] for _ in range(d)]
        for i in range(M):
            for j in range(M):parts[(a*i+b*j)%d].append(i*M+j)
        if any(len(x)!=M*M//d for x in parts):raise ValueError("bad partition")
        if p in centers:
            if e!=d:raise ValueError("nonexact center")
            cs[p]=[tuple(x) for x in parts]
        else:
            group[tuple(sorted(tuple(x) for x in parts))]+=d*(P//e)
    return P,cs,group

def main():
    ledger=json.load(open(sys.argv[1]))
    cap=int(sys.argv[2]);out=Path(sys.argv[3]);ps=exact_support(ledger['support'],cap);rem,steps=peel(ps)
    P,cs,grp=make_data(rem)
    with out.open('w') as f:
        print(P,len(cs),len(grp),file=f)
        for p,parts in sorted(cs.items()):
            print(p,len(parts),file=f)
            for x in parts: print(len(x),*x,file=f)
        for parts,weight in grp.items():
            print(weight,len(parts),file=f)
            for x in parts:print(len(x),*x,file=f)
    print(json.dumps(dict(cap=cap,census=len(ps),remaining=len(rem),peels=len(steps),steps=steps,period=P,groups=len(grp),center_orders={p:len(parts) for p,parts in cs.items()})))
if __name__=='__main__': main()
