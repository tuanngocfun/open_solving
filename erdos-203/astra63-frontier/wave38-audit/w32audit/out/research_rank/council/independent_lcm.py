#!/usr/bin/env python3
"""Source-independent period-divisor certificates, using all proper divisors,
direct modular powers and grouped binomial convolution. No bare asserts."""
from math import gcd,isqrt,comb
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import json

def need(x,msg):
    if not x:raise RuntimeError(msg)

def divisors(n):
    ds=[x for x in range(1,isqrt(n)+1) if n%x==0]
    return sorted(set(ds+[n//x for x in ds]))

def prime_divs(n):
    return [x for x in divisors(n)[1:] if len(divisors(x))==2]

@lru_cache(None)
def G(e): return gcd((1<<e)-1,3**e-1)
@lru_cache(None)
def primitive(e):
    x=G(e)
    for d in reversed(divisors(e)[:-1]):
        g=gcd(x,G(d))
        while g>1:x//=g;g=gcd(x,g)
    return x

def count(n,b):
    k=0
    while pow(b,k+1)<=n:k+=1
    return k

def qval(n,q):
    m=0
    while n%q==0:n//=q;m+=1
    return m

def bucket(e,q,mode):
    n=primitive(e)
    a=pow(2,e//q,n);b=pow(3,e//q,n)
    buckets=[gcd(n,pow(a,t,n)-b) for t in range(q)]+[gcd(n,a-1)]
    rem=n
    full=[]
    for j,g in enumerate(buckets):
        need(all(gcd(g,k)==1 for k in buckets[:j]),'supports overlap')
        y=1
        while (z:=gcd(rem,g))>1:rem//=z;y*=z
        full.append(y)
    need(rem==1,'support gap')
    return [count(v,e+1) for v in (full if mode=='full' else buckets)]

def prove(q,caps):
    total=sum(caps);m=max(caps);d=sum(x>0 for x in caps)
    if total<q:return {'count':total}
    if m<q and total-m<q:return {'direction':[total,m]}
    if d<=q and total<q-1+d:return {'jamison':[total,d]}
    if total<=2*q-2:
        p={0:1}
        for t,k in enumerate(caps[:-1]):
            pp=defaultdict(int)
            for i,a in p.items():
                for j in range(k+1):pp[i+j]=(pp[i+j]+a*comb(k,j)*pow(t,k-j,q))%q
            p=pp
        for j in range(max(0,total-q+1),q):
            if p[j]:return {'polynomial':[j,total-j,p[j]]}

def replay(L, mode='full'):
    Q=prime_divs(L); active=[e for e in divisors(L) if primitive(e)>1]
    init=len(active); steps=[]
    while active:
        change=False
        for q in Q:
            depth=max(qval(e,q) for e in active)
            if not depth:continue
            layer=[e for e in active if qval(e,q)==depth]
            vectors=[bucket(e,q,mode) for e in layer]
            caps=[sum(z) for z in zip(*vectors)]
            why=prove(q,caps)
            if why:
                steps.append(dict(q=q,depth=depth,orders=layer,caps=caps,reason=why))
                active=[x for x in active if x not in layer];change=True
                if not active:break
        if not change:break
    return dict(L=L,mode=mode,start=init,remaining=len(active),steps=steps,survivors=active)

def main():
    source=Path(__file__).resolve().parents[1]/'lcm_scan.jsonl'
    recorded={x['L']:x for x in map(json.loads,source.read_text().splitlines())}
    for L in (60060,90090):
        for mode in ('full','direct'):
            result=replay(L,mode); print(json.dumps(result),flush=True)
            need(result['start']==recorded[L]['geometry']['initial_orders'],'start count')
            need(not result['remaining'],'nonempty universe')
            need(result['steps']==recorded[L]['geometry']['steps'],'trace mismatch')
    print('PASS two universes, two independent directional bucket methods')
if __name__=='__main__':main()
