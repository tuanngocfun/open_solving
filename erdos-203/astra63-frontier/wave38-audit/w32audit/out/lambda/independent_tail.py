#!/usr/bin/env python3
"""Exact same-law first moment generic wheel and genuine head census; no producer imports."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import sys,json
S=10**24; D=F(20,17); E=5_000_000
ROOT=Path(__file__).resolve().parents[3]
rho_path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'w29audit/release_bundle/w28audit/deliver/prior_w21/w17audit/deliver/rho_table.json'
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads(rho_path.read_text())['buckets'].values()}
def need(cond,msg):
    if not cond:raise ValueError(msg)
def ceil(v):return -( -(S*v.numerator)//v.denominator )
def primes(n):
    se=bytearray(b'\x01')*(n+1);se[:2]=b'\x00\x00'
    for r in range(2,isqrt(n)+1):
        if se[r]:se[r*r:n+1:r]=b'\x00'*((n-r*r)//r+1)
    return [r for r in range(n+1) if se[r]]
P=primes(3200)
def prime(p):
    if p<2:return False
    for r in P:
        if r*r>p:return True
        if p%r==0:return p==r
    raise ValueError('primality limit')
def choices(a,b):
    return ((1,) if a>=1 and not (a>=3 and b>=1) else ()) + ((2,) if ((a>=2 and b>=1) or (a==b==0)) else ())
def series(r,M,start,clip=0):
    """Sum each state (r^v mod M,min(v,clip)) exactly, incl preperiod."""
    seen={};seq=[];v=start
    while True:
        state=(pow(r,v,M),min(v,clip))
        if state in seen:break
        seen[state]=v;seq.append((state,v));v+=1
    cycle_start=seen[state]; period=v-cycle_start
    return {k:F(1,r**a)*(F(r**period,r**period-1) if a>=cycle_start else F(1)) for k,a in seq}
def convolution(a,b,M):
    out=defaultdict(F)
    for u,v in a.items():
        for s,t in b.items():out[u*s%M]+=v*t
    return out
def local(r,M,start=0):
    return {k[0]:v for k,v in series(r,M,start).items()}
def wheel_total(q,M):
    f57=convolution(local(5,M),local(7,M),M)
    o={k:D*v for k,v in f57.items()};o[1]+=1-D
    for r in P:
        if not 11<=r<q:continue
        l={k:D*v for k,v in local(r,M,1).items()}
        l[1]=l.get(1,F(0))+1
        o=convolution(o,l,M)
    o=convolution(o,local(q,M,1),M)
    a=series(2,M,0,4);b=series(3,M,0,2)
    z=F(0);zz=F(0)
    for (u,A),w in a.items():
        for (v,B),t in b.items():
            for i in choices(A,B):
                r=sum(f for s,f in o.items() if gcd(i*u*v*s+1,M)==1)
                z+=w*t*r;zz+=rho[A,B]*w*t*r
    return z,zz
def head(q,M,core):
    small=[p for p in P if p<=q]
    count=[0,0];generic=F(0);genuine=F(0);grho=F(0);rgen=F(0);rest=F(0);rest_rho=F(0);gotcore=set()
    def visit(j,e,fac):
        nonlocal generic,genuine,grho,rgen,rest,rest_rho
        if j==len(small):
            d=dict(fac)
            if q not in d:return
            a,b=d.get(2,0),d.get(3,0)
            w=D**(bool(5 in d or 7 in d)+sum(11<=r<q for r in d))/e
            cap=rho[min(a,4),min(b,2)]
            for i in choices(a,b):
                p=i*e+1
                if gcd(p,M)!=1:continue
                count[0]+=1;generic+=w;rgen+=w*cap
                if not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1:continue
                if any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r in d):continue
                count[1]+=1;genuine+=w;grho+=w*cap
                if p in core:gotcore.add(p)
                else:rest+=w;rest_rho+=w*cap
            return
        r=small[j];a=0
        while e<=E:
            visit(j+1,e,fac+([(r,a)] if a else []))
            a+=1;e*=r
    visit(0,1,[])
    need(gotcore==set(core),f'core missing: {core},{gotcore}')
    return count,generic,genuine,rgen,grho,rest,rest_rho
def main():
    for q in [11,13,17,19,23]:
        M=35 if q==11 else 385
        core={11:[23,67,89,199,397,3169],13:[53,79,157,313,1249,1873]}.get(q,[])
        t,tr=wheel_total(q,M)
        n,g,gen,gr,genr,rest,restr=head(q,M,core)
        tail=t-g;tailrho=tr-gr
        need(tail>=0 and tailrho>=0,'negative tail')
        maxrho=max(rho.values())
        row=dict(q=q,M=M,generic_count=n[0],genuine_count=n[1],wheel_m1_S=ceil(t),head_m1_S=ceil(g),genuine_m1_S=ceil(gen),tail_raw_S=ceil(tail),tail_maxrho_S=ceil(tail*maxrho),tail_bucket_rho_S=ceil(tailrho),rest_raw_S=ceil(rest),rest_rho_S=ceil(restr),m1_upper_maxrho_S=ceil((gen+tail)*maxrho),m1_upper_bucket_S=ceil(genr+tailrho),rest_plus_tail_rho_charge_S=ceil((restr+tailrho)/F(17,20)))
        print(json.dumps(row),flush=True)
if __name__=='__main__':main()
