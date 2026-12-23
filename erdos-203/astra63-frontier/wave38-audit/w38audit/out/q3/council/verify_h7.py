#!/usr/bin/env python3
"""Independent modular coefficient check and direct validation of search witnesses."""
import itertools,sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from h_test import exact_cover
q=7
def coefficients(c):
    # polynomial at (X,Y)=(x,1); vertical factors contribute to N only
    a=[1]
    for m,k in enumerate(c[:-1]):
        if not k: continue
        b=[math.comb(k,j)*pow(m,k-j,q)%q for j in range(k+1)]
        z=[0]*(len(a)+k)
        for i,x in enumerate(a):
            for j,y in enumerate(b):z[i+j]=(z[i+j]+x*y)%q
        a=z
    return any(a[i] for i in range(max(0,sum(c)-q+1),min(q,len(a))))
def verify_witness(c,hits):
    if max(c)>=q:
        i=c.index(max(c)); offsets={i:set(range(q))}
    elif all(c): offsets={i:{0} for i in range(q+1)}
    else:
        ids=sorted((i for i,k in enumerate(c) if k),key=lambda i:-c[i])
        if hits is None or len(hits)!=len(ids):raise ValueError('missing witness')
        offsets={i:{j for j in range(q) if h>>j&1} for i,h in zip(ids,hits)}
    if any(len(o)>c[i] for i,o in offsets.items()):raise ValueError('too many offsets')
    for x in range(q):
        for y in range(q):
            if not any((y if i==q else (x+i*y))%q in o for i,o in offsets.items()):raise ValueError((c,'witness uncovered',x,y))
neg=pos=0
for n in range(13):
    nn=pp=0
    # stars-and-bars independent enumeration
    for b in itertools.combinations(range(n+q),q):
        c=tuple(t-s-1 for s,t in zip((-1,)+b,b+(n+q,)))
        if coefficients(c):nn+=1
        else:
            yes,hits,nodes=exact_cover(q,c)
            if not yes:raise ValueError(('no found cover',c))
            verify_witness(c,hits);pp+=1
    print(n,nn,pp,flush=True);neg+=nn;pos+=pp
if (neg,pos)!=(110125,15845):raise ValueError('counts')
print('PASS',neg,pos,neg+pos)
