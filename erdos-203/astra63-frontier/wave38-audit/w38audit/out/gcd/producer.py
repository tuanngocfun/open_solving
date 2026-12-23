#!/usr/bin/env python3
"""Independent exact integer support/capacity producer.
Uses direct q-primary group powers, all proper divisors, optional GMP batch.
No bare assert; no assumption that any offsets are distinct.
"""
import argparse,json,subprocess
from math import gcd,isqrt,comb
from functools import lru_cache
from pathlib import Path
from collections import defaultdict
CACHE={}
def need(x,msg):
    if not x:raise RuntimeError(msg)
@lru_cache(None)
def divs(n):
    d=[i for i in range(1,isqrt(n)+1) if n%i==0]
    return tuple(sorted(set(d+[n//i for i in d])))
def prime_divs(n):return tuple(d for d in divs(n)[1:] if len(divs(d))==2)
def fill_cache(values):
    allv=sorted(set(d for e in values for d in divs(e)).difference(CACHE))
    if not allv:return
    exe=Path(__file__).resolve().with_name('gcd_batch')
    if not exe.exists():
        for e in allv:CACHE[e]=gcd((1<<e)-1,3**e-1)
        return
    inp='\n'.join(map(str,allv))+'\n'
    out=subprocess.run([str(exe)],input=inp,text=True,capture_output=True,check=True)
    got={int(e):int(v,16) for e,v in (l.split() for l in out.stdout.splitlines())}
    need(list(sorted(got))==allv,'missing gcd batch rows')
    # deterministic spot parity via Python and modular vanishing of all values.
    for i,e in enumerate(allv):
        g=got[e]
        need(g>=1 and (pow(2,e,g)==1%g and pow(3,e,g)==1%g),'nondivisor gcd output')
        if i%127==0:need(g==gcd((1<<e)-1,3**e-1),'stdlib parity')
    CACHE.update(got)
@lru_cache(None)
def primitive(e):
    x=CACHE[e]
    for d in reversed(divs(e)[:-1]):
        t=CACHE[d]
        while (g:=gcd(x,t))>1:x//=g
    return x
def ilog(n,b):
    k=0
    while n>=b:n//=b;k+=1
    return k
@lru_cache(None)
def caps(e,q):
    p=primitive(e)
    if p==1:return (0,)*(q+1)
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    gs=[gcd(pow(a,m,p)-b,p) for m in range(q)]+[gcd(a-1,p)]
    rem=p
    for i,g in enumerate(gs):
        need(all(gcd(h,g)==1 for h in gs[:i]),'overlapping normal prime support')
        while (d:=gcd(rem,g))>1:rem//=d
    need(rem==1,'incomplete direction partition')
    return tuple(ilog(g,e+1) for g in gs)
def prove(q,cs):
    N=sum(cs);M=max(cs);D=sum(x>0 for x in cs)
    if N<q:return ['count',N]
    if M<q and N-M<q:return ['direction',N,M]
    if D<=q and N<q-1+D:return ['jamison',N,D]
    if N<=2*q-2:
        p={0:1}
        for m,k in enumerate(cs[:-1]):
            np=defaultdict(int)
            for i,a in p.items():
                for j in range(k+1):np[i+j]=(np[i+j]+a*comb(k,j)*pow(m,k-j,q))%q
            p=np
        for j in range(max(0,N-q+1),q):
            if p[j]:return ['polynomial',j,N-j,p[j]]
def vq(n,q):
    m=0
    while n%q==0:n//=q;m+=1
    return m
def peel(L):
    fill_cache(divs(L)); active=[e for e in divs(L) if primitive(e)>1]; init=active[:]
    steps=[]
    while active:
        change=False
        for q in prime_divs(L):
            m=max(vq(e,q) for e in active)
            if not m:continue
            rows=[e for e in active if vq(e,q)==m]
            cs=[sum(t) for t in zip(*(caps(e,q) for e in rows))]
            pr=prove(q,cs)
            if pr:
                steps.append(dict(q=q,depth=m,N=sum(cs),D=sum(x>0 for x in cs),maxdir=max(cs),caps=cs,orders=rows,proof=pr))
                active=[e for e in active if e not in rows]
                change=True
                if not active:break
        if not change:break
    return dict(L=L,init_types=len(init),max_genuine_order=max(init,default=0),remaining=active,steps=steps,scope='all indices; fixed finite L divisors')
def threshold(q,M,B):
    need(q in prime_divs(q),'prime q')
    es=[q**M*s for s in range(1,B+1) if s%q]
    fill_cache(es)
    cs=[0]*(q+1);best=None;checks=[]
    for s in range(1,B+1):
        if s%q:
            cs=[x+y for x,y in zip(cs,caps(q**M*s,q))]
        pr=prove(q,cs)
        if pr:best=dict(B=s,caps=cs[:],N=sum(cs),D=sum(x>0 for x in cs),maxdir=max(cs),proof=pr)
        checks.append(bool(pr))
    return dict(q=q,M=M,scan_B=B,best=best,first_test_failure=next((i+1 for i,x in enumerate(checks) if not x),None),last_test_pass=bool(checks[-1]),scope='local necessary condition at maximal q-depth M, not global proof')
def main():
    p=argparse.ArgumentParser();p.add_argument('--L',type=int,nargs='+');p.add_argument('--layer',nargs=3,type=int,action='append',default=[])
    a=p.parse_args()
    for L in a.L or []:print(json.dumps(peel(L)),flush=True)
    for q,M,B in a.layer:print(json.dumps(threshold(q,M,B)),flush=True)
if __name__=='__main__':main()
