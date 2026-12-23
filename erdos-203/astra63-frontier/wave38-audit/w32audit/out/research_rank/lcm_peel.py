#!/usr/bin/env python3
"""Factorization-free finite-order-universe peeling. No bound on p or index."""
from math import gcd
from functools import lru_cache
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'indexfree'))
from directional_capacity import G, exact_support, floor_log, prime_divs, short_vectors
@lru_cache(None)
def capacity(e,q):
    P=exact_support(e); rows=[]; n=e//q
    for _,a,b in (short_vectors(q)[j] for j in range(q+1)):
        R=abs(2**(n*max(a,0))*3**(n*max(b,0))-2**(n*max(-a,0))*3**(n*max(-b,0)))
        if not R: raise ValueError('zero relation')
        d=gcd(P,R);rows.append(d)
    rem=P
    for j,d in enumerate(rows):
        if any(gcd(d,x)>1 for x in rows[:j]): raise ValueError('overlap')
        while (g:=gcd(rem,d))>1: rem//=g
    if rem!=1:raise ValueError('incomplete')
    return tuple(floor_log(d,e+1) for d in rows)

def vq(e,q):
    m=0
    while e%q==0: e//=q;m+=1
    return m

def divisors(L):
    d=[1]; t=L
    for q in prime_divs(L):
        m=vq(t,q)
        d=[x*q**i for x in d for i in range(m+1)]
    return sorted(d)

def test(q,caps):
    N=sum(caps);D=sum(c>0 for c in caps);M=max(caps)
    if N<q:return {'count': N}
    if M<q and N-M<q:return {'direction': [N,M]}
    if D<=q and N<q-1+D:return {'jamison': [N,D]}
    if N<=2*q-2:
        h=[1]
        for m,c in enumerate(caps[:-1]):
            for _ in range(c):
                z=[0]*(len(h)+1)
                for i,a in enumerate(h):
                    z[i]=(z[i]+m*a)%q;z[i+1]=(z[i+1]+a)%q
                h=z
        for i in range(max(0,N-q+1),min(q-1,len(h)-1)+1):
            if h[i]: return {'polynomial':[i,N-i,h[i]]}
    return None

def peel(L,geometry=True):
    # exact support strips lower-order factors; value 1 means no prime at this exact order.
    active={e for e in divisors(L) if exact_support(e)>1}
    initial=len(active);rounds=[]
    while active:
        changed=False
        for q in prime_divs(L):
            M=max(vq(e,q) for e in active)
            if M==0:continue
            es=sorted(e for e in active if vq(e,q)==M)
            caps=[sum(x) for x in zip(*(capacity(e,q) for e in es))] if geometry else None
            why=test(q,caps) if geometry else ({'raw_count':sum(floor_log(exact_support(e),e+1) for e in es)} if sum(floor_log(exact_support(e),e+1) for e in es)<q else None)
            if why:
                rounds.append({'q':q,'depth':M,'orders':es,'reason':why,'caps':caps})
                active.difference_update(es);changed=True
                if not active:break
        if not changed:break
    return {'L':L,'geometry':geometry,'initial_orders':initial,'remaining_orders':len(active),'survivor_orders':sorted(active),'steps':rounds}

if __name__=='__main__':
    for L in map(int,sys.argv[1:]):
        a=peel(L,False); b=peel(L,True)
        print(json.dumps({'L':L,'count':a,'geometry':b}),flush=True)
