#!/usr/bin/env python3
"""Independent exact order-cap CRT peel and quotient weighted-fan maximum."""
import argparse,json
from pathlib import Path
from fractions import Fraction
from itertools import product
from collections import defaultdict
from math import gcd,lcm

def factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out

def ppower(n,q):
    k=1
    while n%q==0:n//=q;k*=q
    return k

def peel(rows):
    remaining=dict(rows); steps=[]
    while remaining:
        choices=[]
        for q in sorted({q for e in remaining.values() for q in factors(e)}):
            ps=[p for p,e in remaining.items() if e%q==0]
            s=sum((Fraction(1,ppower(remaining[p],q)) for p in ps),Fraction())
            if s<1:choices.append((-len(ps),q,s,ps))
        if not choices:break
        _,q,s,ps=min(choices)
        steps.append(dict(q=q,sum=str(s),removed=[(p,remaining[p]) for p in ps]))
        for p in ps:del remaining[p]
    return remaining,steps

def projection(rows,m,center=(5,7,11,13)):
    c=[p for p in center if p in rows and m%rows[p]==0]
    # P is the full period, and also contains quotient modulus; only use integer weights.
    P=lcm(m,*rows.values())
    n=m*m; full=(1<<n)-1;groups=defaultdict(int); cf=[]
    for p,e in rows.items():
        d=gcd(m,e); a=pow(2,e//d,p); b=pow(3,e//d,p)
        masks=defaultdict(int)
        ai=1
        for i in range(m):
            bj=1
            for j in range(m):
                masks[ai*bj%p]|=1<<(m*i+j)
                bj=bj*b%p
            ai=ai*a%p
        if len(masks)!=d:raise ValueError((p,e,m,d))
        fs=tuple(sorted(masks.values()))
        if p in c: cf.append((0,)+fs)
        else:groups[fs]+=d*(P//e)
    best=-1; states=0
    for fs in product(*cf):
        u=0
        for mask in fs:u|=mask
        r=full^u; score=u.bit_count()*P
        for ff,weight in groups.items(): score+=max((r&f).bit_count() for f in ff)*weight
        if score>best:best=score
        states+=1
    return dict(m=m,center=c,groups=len(groups),states=states,bound=str(Fraction(best,n*P)),strict=best<n*P)

def evaluate(rows,cap,ms):
    rows=[(p,e) for p,e in rows if e<=cap]
    rem,steps=peel(rows)
    return dict(M=cap,initial=len(rows),remaining=len(rem),remaining_support=sorted(rem.items()),peels=steps,projections=[projection(rem,m) for m in ms])

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--ledger",type=Path,required=True);ap.add_argument("--caps",nargs="+",type=int,required=True);ap.add_argument("--ms",nargs="+",type=int,default=[60]);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args();ledger=json.loads(a.ledger.read_text())
    if max(a.caps)>ledger['cap']:raise ValueError("cap exceeding verified ledger")
    results=[]
    for c in a.caps:
        r=evaluate(ledger['support'],c,a.ms); results.append(r)
        print(c,r['initial'],r['remaining'],r['projections'],flush=True)
        a.out.write_text(json.dumps(results,separators=(',',':'))+'\n')
if __name__=='__main__':main()
