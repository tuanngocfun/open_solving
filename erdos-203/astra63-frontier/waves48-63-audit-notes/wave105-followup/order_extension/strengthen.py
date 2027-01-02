#!/usr/bin/env python3
"""Branch-and-bound weighted fan: extra exact centre chosen only when parent bound is above target."""
from project import peel
from collections import defaultdict
from itertools import product
from math import gcd,lcm
from fractions import Fraction
import json,argparse
from pathlib import Path

def improve(rows,m,center=(5,7,11,13),extra=31):
    P=lcm(m,*rows.values());n=m*m;full=(1<<n)-1
    c=[p for p in center if p in rows and m%rows[p]==0]
    if extra in c or extra not in rows or m%rows[extra]:raise ValueError("extra must have exact quotient fibres")
    groups=defaultdict(int); cf=[]; tail=None
    for p,e in rows.items():
        d=gcd(m,e);a=pow(2,e//d,p);b=pow(3,e//d,p)
        masks=defaultdict(int)
        ai=1
        for i in range(m):
            bj=1
            for j in range(m):
                masks[ai*bj%p]|=1<<(m*i+j);bj=bj*b%p
            ai=ai*a%p
        if len(masks)!=d:raise ValueError((p,e,m,d))
        fs=tuple(sorted(masks.values()))
        if p in c:cf.append((0,)+fs)
        elif p==extra:tail=fs
        else:groups[fs]+=d*(P//e)
    if tail is None:raise ValueError(extra)
    best=-1;parents=expanded=pruned=0
    def bound(u):
        r=full^u
        s=u.bit_count()*P
        for ff,w in groups.items():s+=max((r&f).bit_count() for f in ff)*w
        return s
    for fs in product(*cf):
        parents+=1;u=0
        for mask in fs:u|=mask
        r=full^u
        upper=bound(u)+max((r&f).bit_count() for f in tail)*P
        if upper<n*P:
            pruned+=1;best=max(best,upper);continue
        for f in (0,)+tail:
            expanded+=1;best=max(best,bound(u|f))
    return dict(m=m,base_centers=c,extra=extra,groups=len(groups),parent_states=parents,pruned_parents=pruned,expanded_states=expanded,bound=str(Fraction(best,n*P)),strict=best<n*P)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--ledger",type=Path,required=True);ap.add_argument("--caps",type=int,nargs='+',required=True);ap.add_argument("--extra",type=int,default=31);ap.add_argument("--m",type=int,default=60);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args();l=json.loads(a.ledger.read_text())
    if max(a.caps)>l['cap']:raise ValueError("cap exceeding verified ledger")
    results=[]
    for cap in a.caps:
        rem,steps=peel([(p,e) for p,e in l['support'] if e<=cap]);r=improve(rem,a.m,extra=a.extra)
        results.append(dict(M=cap,remaining=len(rem),**r));print(cap,r,flush=True);a.out.write_text(json.dumps(results,separators=(',',':'))+'\n')
if __name__=='__main__':main()
