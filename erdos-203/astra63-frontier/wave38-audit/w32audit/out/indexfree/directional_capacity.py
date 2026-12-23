#!/usr/bin/env python3
"""Factorization-free bounds for maximal q-primary direction multiplicities.
No bound on p or index i_p. Finite e set only. stdlib, exact integers.
"""
from functools import lru_cache
from math import gcd
from itertools import product
import argparse,json

def need(x,msg):
    if not x: raise RuntimeError(msg)

def prime_divs(n):
    r=2
    while r*r<=n:
        if n%r==0:
            yield r
            while n%r==0: n//=r
        r+=1
    if n>1: yield n

@lru_cache(None)
def G(e): return gcd(2**e-1,3**e-1)

def exact_support(e):
    n=G(e)
    # Any prime common to a strict-divisor gcd has joint order < e.
    for r in prime_divs(e):
        lower=G(e//r)
        while True:
            d=gcd(n,lower)
            if d==1: break
            n//=d
    return n

def floor_log(n,b):
    need(n>=1 and b>=2,'floor_log domain')
    k=0
    while n>=b:
        n//=b;k+=1
    return k

def short_vectors(q):
    # Normals (1,t), t=0,...,q-1, plus (0,1).
    # Avoid float dependency in actual proof replay.
    from math import isqrt
    t=isqrt(q)
    result={}
    for a,b in product(range(-t,t+1), repeat=2):
        if a==b==0 or gcd(a,b)!=1: continue
        # signs normalized; weighted bit-length proxy only ranks candidates.
        if a<0 or (a==0 and b<0): continue
        sig=q if b==0 else (-a*pow(b,-1,q))%q
        # integer height for exponent scaling: max(2^a+3^b+, 2^a−3^b−)
        h=max(2**max(a,0)*3**max(b,0),2**max(-a,0)*3**max(-b,0))
        if sig not in result or h<result[sig][0]: result[sig]=(h,a,b)
    need(len(result)==q+1,'all normals')
    return result

def layer(q,M,B):
    need(q>=2 and list(prime_divs(q))==[q],'q prime')
    v=short_vectors(q)
    caps=[0]*(q+1); raw=0; primitive=0; per=[]
    for s in range(1,B+1):
        if s%q==0: continue
        e=q**M*s; raw+=floor_log(G(e),e+1)
        P=exact_support(e); primitive+=floor_log(P,e+1)
        masses=[]
        for sig in range(q+1):
            _,a,b=v[sig]; n=e//q
            R=abs(pow(2,n*max(a,0))*pow(3,n*max(b,0))-pow(2,n*max(-a,0))*pow(3,n*max(-b,0)))
            need(R>0,'nonzero integer relation')
            d=gcd(P,R)
            for m in masses: need(gcd(d,m)==1,'normal support disjoint')
            masses.append(d); caps[sig]+=floor_log(d,e+1)
        # Every prime dividing P must occur in exactly one bucket.
        rem=P
        for d in masses:
            while True:
                g=gcd(rem,d)
                if g==1: break
                rem//=g
        need(rem==1,'partition completeness')
        per.append({'s':s,'e':e,'primitive_bits':P.bit_length(),'positive_caps':{str(j):floor_log(d,e+1) for j,d in enumerate(masses) if floor_log(d,e+1)}})
    D=sum(c>0 for c in caps); N=sum(caps)
    # No-cover certificates need only hold on upper-enlarged histogram.
    proof=[]
    if N<q: proof.append('capacity_count')
    if caps and max(caps)<q and N-max(caps)<q: proof.append('capacity_direction')
    if N and D<=q and N<q-1+D: proof.append('jamison')
    # If a central leading homogeneous coefficient survives, no offsets can cover.
    witness=None
    if 0<N<=2*q-2:
        # H(X,Y)=prod_{m<q}(X+mY)^cap[m] * Y^cap[q].
        h=[1]
        for m,c in enumerate(caps[:-1]):
            for _ in range(c):
                hh=[0]*(len(h)+1)
                for j,vv in enumerate(h):
                    hh[j]=(hh[j]+m*vv)%q; hh[j+1]=(hh[j+1]+vv)%q
                h=hh
        witness=next(((j,h[j]) for j in range(max(0,N-q+1),min(q-1,len(h)-1)+1) if h[j]),None)
        if witness is not None: proof.append('polynomial')
    return dict(q=q,M=M,B=B,raw_capacity=raw,primitive_capacity=primitive,
      directional_capacity=N,positive_directions=D,max_dir=max(caps),caps=caps,proof=proof,polynomial_witness=witness,per_order=per)

def main():
    a=argparse.ArgumentParser();a.add_argument('--q',nargs='+',type=int,default=[7,11,13,17,19,23,29,31]);a.add_argument('--B',type=int,default=8);a.add_argument('--M',type=int,default=1); x=a.parse_args()
    for q in x.q: print(json.dumps(layer(q,x.M,x.B)),flush=True)

if __name__=='__main__':main()
