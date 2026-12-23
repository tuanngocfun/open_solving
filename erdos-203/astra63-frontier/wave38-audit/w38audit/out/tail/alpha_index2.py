#!/usr/bin/env python3
"""Rigorous index<=2 all-prime first moments by exact smooth residue series.
NOT pointwise or conditionally uniform BBMST distortion. No bare asserts.
"""
import argparse,json
from math import gcd,isqrt
from collections import defaultdict
from array import array
S=10**24; M=385
def need(c,m):
    if not c:raise ValueError(m)
def cd(a,b):return -(-a//b)
def primes(N):
    s=bytearray(b'\1')*(N+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if s[p]:s[p*p:N+1:p]=b'\0'*((N-p*p)//p+1)
    return [i for i in range(N+1) if s[i]],s

def choices(a,b):
    # Necessary mod24 restrictions: index1 p=e+1 impossible if 24|e;
    # index2 both 2 and 3 squares imply p≡±1 mod24.
    return ((1,) if a>=1 and not(a>=3 and b>=1) else ()) +((2,) if (a>=2 and b>=1) or(a==0 and b==0) else ())

def series(r,start,clip):
    # All valuation states: eventually periodic in (r^v mod M,min(v,clip)).
    # Exact geometric weights rounded UP to scale S.
    seen={}; v=start
    while True:
        state=(pow(r,v,M),min(v,clip))
        if state in seen:break
        seen[state]=v;v+=1
    c=seen[state];L=v-c
    return {k:cd(S*r**L,r**a*(r**L-1)) if a>=c else cd(S,r**a) for k,a in seen.items()}
def conv(a,b):
    c=defaultdict(int)
    for u,v in a.items():
        for s,t in b.items():c[u*s%M]+=v*t
    return {k:cd(v,S) for k,v in c.items()}
def local(r,start):
    return {k[0]:v for k,v in series(r,start,0).items()}

def run(X,rmax=199,rmin=23):
    PS,_=primes(rmax);Q=[p for p in PS if p>=rmin]
    need(rmin>11,"M=385 excludes wheel primes only below min stage")
    a=series(2,0,4);b=series(3,0,2)
    base=defaultdict(int)
    for (u,A),w in a.items():
        for (v,B),t in b.items():
            for i in choices(A,B):base[i*u*v%M]+=w*t
    base={k:cd(v,S) for k,v in base.items()}
    prior={1:S};full={}
    for r in (p for p in PS if p>=5):
        if r in Q:
            c=conv(prior,local(r,1))
            full[r]=cd(sum(x*y for u,x in base.items() for v,y in c.items() if gcd((u*v+1)%M,M)==1),S)
        prior=conv(prior,local(r,0))
    # lp is largest prime factor ≤rmax. smooth[n] recurrence rejects all
    # remaining large factors; then lp is true largest prime factor.
    _,prime=primes(X)
    lp=array('I',[0])*(X+1)
    for p in PS:lp[p:X+1:p]=array('I',[p])*((X-p)//p+1)
    smooth=bytearray(X+1);smooth[1]=1
    head=defaultdict(int);gh=defaultdict(int);count=defaultdict(int);cn=defaultdict(int)
    for e in range(2,X):
        r=lp[e]
        if not r or not smooth[e//r]:continue
        smooth[e]=1
        if r<rmin:continue
        a=(e&-e).bit_length()-1;b=0;n=e
        while n%3==0:n//=3;b+=1
        for i in choices(a,b):
            p=i*e+1
            if p>X or gcd(p,M)!=1:continue
            head[r]+=S//e;cn[r]+=1
            if not prime[p] or pow(2,e,p)!=1 or pow(3,e,p)!=1:continue
            m=e;fs=[]
            while m>1:
                t=lp[m];fs.append(t)
                while m%t==0:m//=t
            if any(pow(2,e//t,p)==1 and pow(3,e//t,p)==1 for t in fs):continue
            gh[r]+=cd(S,e);count[r]+=1
    rows=[]
    for r in Q:
        need(full[r]>=head[r],"nonnegative generic tail")
        rows.append(dict(r=r,generic_head_count=cn[r],genuine_head_count=count[r],full_upper=full[r],head_lower=head[r],tail_upper=full[r]-head[r],genuine_head_upper=gh[r],total_upper=gh[r]+full[r]-head[r]))
    total={k:sum(x[k] for x in rows) for k in ("generic_head_count","genuine_head_count","full_upper","head_lower","tail_upper","genuine_head_upper","total_upper")}
    print(json.dumps(dict(scope="unconditional Haar first moment; index<=2 only",S=S,X=X,M=M,rows=rows,aggregate=total),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('--X',type=int,default=5_000_000);p.add_argument('--rmax',type=int,default=199);a=p.parse_args();run(a.X,a.rmax)
