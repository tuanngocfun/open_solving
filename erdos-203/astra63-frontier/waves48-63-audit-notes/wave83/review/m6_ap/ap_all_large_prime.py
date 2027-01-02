#!/usr/bin/env python3
"""Proof certificates for AP q>=23: all lifts with fixed singleton projections.
Inactive labels have no bearing; t != 0 is scaled to t=1.
For each active subset of <=2 labels, produce integer combination of
mandatory equations certifying contradiction unless one of four explicit
witness families applies.
"""
from itertools import combinations,product
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from functools import reduce
from pathlib import Path
import json

def forced_rows(k,extra):
    A=B=tuple(range(-5,6))
    C=set(range(k-9,10-k))|{z for f,z in extra if f=='C'}
    D=set(range(-k,k+1))|{z for f,z in extra if f=='D'}
    rows=[]
    for a,b in product(A,B):
        s=(a+b in C);d=(a-b in D)
        if not s and not d:raise ValueError('uncovered projection')
        if s==d:continue
        f,z,sgn,rhs=('C',a+b,1,0) if s else ('D',a-b,-1,-b)
        rows.append((a,b,f,z,{('A',a):1,('B',b):sgn,(f,z):-1},rhs))
    return rows

def axpy(a,b,s):
    for k,v in b.items():
        nv=a.get(k,0)-s*v
        if nv:a[k]=nv
        elif k in a:del a[k]

def contradiction(rows):
    basis={}
    for i,row in enumerate(rows):
        v={k:F(c) for k,c in row[4].items()};r=F(row[5]);u={i:F(1)}
        while v:
            p=min(v)
            if p not in basis:
                s=v[p]
                basis[p]=({k:c/s for k,c in v.items()},r/s,{k:c/s for k,c in u.items()})
                break
            w,z,t=basis[p];s=v[p]
            axpy(v,w,s);r-=s*z;axpy(u,t,s)
        else:
            if not r:continue
            L=lcm(r.denominator,*(x.denominator for x in u.values()))
            rr=int(r*L);uu={i:int(c*L) for i,c in u.items()}
            G=reduce(gcd,[rr,*uu.values()]);rr//=G;uu={i:c//G for i,c in uu.items()}
            vcheck={};rhs=0
            for j,c in uu.items():
                axpy(vcheck,rows[j][4],-c);rhs+=c*rows[j][5]
            if vcheck or rhs!=rr or not rr:raise ValueError('invalid contradiction')
            return rr,[[*rows[j][:4],c] for j,c in sorted(uu.items())]
    return None

def factors(n):
    n=abs(n);out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out

def main():
    sat_pairs={((-10,-9)),((-10,9)),((-9,10)),((9,10))}
    out=[];sat_count=0;rhs_values=set();exceptional=set()
    for k in range(1,5):
        active=[(f,z) for f,S in [('C',set(range(k-9,10-k))),('D',set(range(-k,k+1)))] for z in range(-10,11) if z not in S]
        for s in range(3):
            for extra in combinations(active,s):
                maybe=k==1 and s==2 and all(f=='C' for f,z in extra) and tuple(z for f,z in extra) in sat_pairs
                cert=contradiction(forced_rows(k,extra))
                if maybe:
                    if cert is not None:raise ValueError(('unexpected contradiction',extra))
                    # All uncovered sums correspond to exactly three pairs, D projections distinct.
                    C=set(range(-8,9))|{z for f,z in extra}
                    pairs=[(a,b) for a,b in product(range(-5,6),repeat=2) if a+b not in C]
                    if len(pairs)!=3 or {a-b for a,b in pairs}!={-1,0,1}:raise ValueError('bad witness')
                    out.append(dict(k=k,extra=extra,status='cover_all_depth',missing_pairs=pairs))
                    sat_count+=1
                else:
                    if cert is None:raise ValueError(('unexpected rational compatibility',k,extra))
                    rhs,terms=cert;rhs_values.add(abs(rhs));exceptional.update(factors(rhs))
                    out.append(dict(k=k,extra=extra,status='contradiction',rhs=rhs,terms=terms))
    report=dict(active_configurations=len(out),cover_families=sat_count,contradictions=len(out)-sat_count,absolute_rhs_values=sorted(rhs_values),exceptional_primes=sorted(exceptional),rows=out)
    Path(__file__).with_name('ap_all_large_prime.json').write_text(json.dumps(report,separators=(',',':'))+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2))
    if any(p>=23 for p in exceptional):raise ValueError('unhandled exceptional prime')
if __name__=='__main__':main()
