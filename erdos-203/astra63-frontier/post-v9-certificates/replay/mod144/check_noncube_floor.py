#!/usr/bin/env python3
"""Exact dual check for a fixed five-anchor first-moment rank majorant."""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
from collections import Counter, defaultdict
import json

import frontier_base as f

def canonical(t):
    h,a,b=t
    return min((h,u*a%h,u*b%h) for u in range(h) if gcd(u,h)==1)

def bounds(data):
    rep=tuple(data['noncube_orbit']); N=data['budget']; j=data['B_count']
    assert rep==(0,3,0,9,0) and N==2548 and j==171
    assert rep in f.orbit_reps(False)
    pts=f.safe_cells(False,rep)
    table={p:(g,canonical(t),c) for p,e,g,t,c,lock in f.finite_profiles()}
    Bs=sorted((c for g,t,c in table.values() if g==1),reverse=True)
    assert len(Bs)>=j and (B:=sum(Bs[:j],F(0)))<1
    cut=data['A_plus_C_primes']
    assert len(cut)==len(set(cut))==N-j
    load=defaultdict(F)
    groups=Counter()
    for p in cut:
        g,t,c=table[p]
        assert g in (0,2)
        groups[g]+=1
        load[t]+=c*(1-B if g==0 else 1)

    used=set(); terms=[]
    for tt,choices in data['target_mixtures']:
        t=tuple(tt); h,a,b=t
        assert t not in used and t in load
        used.add(t)
        assert len(choices)==len({r for r,w in choices})
        ps=[(r,F(w)) for r,w in choices]
        assert sum(p for r,p in ps)==1
        assert all(type(r) is int and 0<=r<h and p>0 for r,p in ps)
        terms.extend((t,r,load[t]*p) for r,p in ps)
    assert used==set(load)

    den=lcm(B.denominator,*(x.denominator for t,r,x in terms))
    charges=[B.numerator*(den//B.denominator)]*len(pts)
    for (h,a,b),r,x in terms:
        w=x.numerator*(den//x.denominator)
        for i, (k,l) in enumerate(pts):
            if (a*k+b*l)%h==r:
                charges[i]+=w
    cap=F(min(charges),den)
    # If the sum of ALL known A caps is >= 1, use the split charging
    # all known A rows and filling the remaining slots with known C rows.
    # Each C cap is at least c/h since its h target classes partition the law.
    A_count=sum(g==0 for g,t,c in table.values())
    C_lo=sorted((c/t[0] for g,t,c in table.values() if g==2),reverse=True)
    assert 0<A_count<N and len(C_lo)>=N-A_count
    cap=min(cap,1+sum(C_lo[:N-A_count],F(0)))
    return cap,groups,len(pts),len(terms)

if __name__=='__main__':
    x=json.loads(Path(__file__).with_name('noncube_floor.json').read_text())
    floor,groups,n,m=bounds(x)
    scale=10**10
    lower=floor.numerator*scale//floor.denominator
    assert lower==10146201293 and floor>1
    print('noncube fixed-layout method floor: budget',x['budget'],'orbit',tuple(x['noncube_orbit']),
          'split',(groups[0],x['B_count'],groups[2]),'cells',n,'terms',m)
    print('certified lower bound:',lower,'/',scale,'(no unseen-order contribution)')

