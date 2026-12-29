#!/usr/bin/env python3
"""Independent exact M6 bound replay; pure G1/G2 model only."""
import json, itertools, math, sys
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path

def need(b,msg):
    if not b: raise ValueError(msg)

def factors(n):
    result={}
    for p in range(2,math.isqrt(n)+1):
        if p*p>n: break
        while n%p==0:
            result[p]=result.get(p,1)*p
            n//=p
    if n>1: result[n]=n
    return result

def isprime(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))

def capacity(q,k):
    e=q*q*k
    g=math.gcd((1<<e)-1,3**e-1)
    for d in range(1,math.isqrt(e)+1):
        if e%d: continue
        for v in {d,e//d}-{e}:
            h=math.gcd(g,math.gcd((1<<v)-1,3**v-1))
            while h>1:
                g//=h
                h=math.gcd(g,h)
    nprod=1
    c=0
    j=1
    s=math.lcm(2,e)
    while nprod*(1+j*s)<=g:
        if isprime(1+j*s):
            nprod*=1+j*s
            c+=1
        j+=1
    return (c,int(g>1))

def bound(caps,cut,forbidden,combine):
    floor=min(k for k in range(cut,cut+len(forbidden)+1) if k not in forbidden)
    slots=sorted(k for k in caps if k<cut and caps[k])
    need(all(caps[k]==1 for k in slots),'unexpected multiplicity')
    lev={k:factors(k) for k in slots}
    @lru_cache(None)
    def loss(power):
        m=((floor+power-1)//power)*power
        while m in forbidden: m+=power
        return F(1,floor)-F(1,m)
    @lru_cache(None)
    def compatible(atoms):
        return all(loss(math.prod(c))>=sum(map(loss,c)) for r in range(2,len(atoms)+1) for c in itertools.combinations(atoms,r))
    @lru_cache(None)
    def safe_sets(atoms):
        rmax=len(atoms) if combine else min(1,len(atoms))
        return [c for r in range(rmax+1) for c in itertools.combinations(atoms,r) if compatible(c)]
    allatoms=sorted({(p,d) for k in slots for p,d in lev[k].items()},reverse=True)
    scale=math.lcm(floor,*slots,*(loss(d).denominator for p,d in allatoms))
    weights=[int(scale*(F(1,k)-F(1,floor))) for k in slots]
    masks=[(p,d,sum(1<<i for i,k in enumerate(slots) if k%d==0),int(scale*loss(d))) for p,d in allatoms]
    raw=0
    prev=0
    best=-10**100
    bestmask=0
    # Gray code visits all low selections, incrementally updates exact raw mass.
    for i in range(1<<len(slots)):
        mask=i^(i>>1)
        delta=mask^prev
        if delta:
            j=delta.bit_length()-1
            raw+=(1 if mask&delta else -1)*weights[j]
        prev=mask
        if raw<=best: continue
        selected=set()
        deb={}
        for p,d,bits,w in masks:
            if p in selected or not mask&bits: continue
            selected.add(p)
            deficit=p-(mask&bits).bit_count()
            if w>0 and deficit>0: deb[d]=deficit*w
        debit=max(sum(deb[d] for d in sub) for sub in safe_sets(tuple(sorted(deb))))
        obj=raw-debit
        if obj>best:
            best=obj;bestmask=mask
    off=F(best,scale)
    kmin=math.ceil((12-off)*floor)
    return {'floor':floor,'choices':1<<len(slots),'K_min':kmin,'offset':str(off),'deficit':str(12-off-F(kmin-1,floor)),'low':[k for i,k in enumerate(slots) if bestmask>>i&1]}

def main():
    base=Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    rows={}
    for line in (base/'wave77/review/tail/capacity-1024.tsv').read_text().splitlines():
        q,k,c,nz=map(int,line.split())
        need((q,k) not in rows,'duplicate row')
        rows[q,k]=c,nz
    need(len(rows)==6144,'row count')
    fresh={k:capacity(13,k) for k in range(59,187)}
    need(all(rows[13,k]==v for k,v in fresh.items()),'fresh capacity mismatch')
    caps={2:1,42:1,47:1}|{k:v[0] for k,v in fresh.items()}
    result={'fresh_primitive_capacity_matching_rows':len(fresh)}
    spec=[('abstract_w64',123,set(),True,1412),('forbid4',123,{123,125,126,130},True,1424),('forbid8',123,set(range(123,131)),True,1503),('w128',187,set(),False,2135),('w128_combined',187,set(),True,2136)]
    for name,cut,forbidden,combine,expect in spec:
        need(all(caps[k]==0 for k in forbidden),'invalid forbidden')
        out=bound(caps,cut,forbidden,combine)
        need(out['K_min']==expect,(name,out))
        result[name]=out
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=='__main__': main()
