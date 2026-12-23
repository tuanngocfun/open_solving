#!/usr/bin/env python3
"""Independently enumerate q23 weighted first moment; target-specific sparse pair."""
import json
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import gcd,isqrt
HERE=Path(__file__).resolve().parent
S=10**24; E=5_000_000; M=385; R=23; D=F(20,17); DELTA=F(3,20)
def need(c,m):
    if not c:raise ValueError(m)
def ceil(x):return -(-x.numerator//x.denominator)
def floor(x):return x.numerator//x.denominator
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads((HERE/'rho_table.json').read_text())['buckets'].values()}
ps=(2,3,5,7,11,13,17,19,23)
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def choices(a,b):
    return ((1,) if a>=1 and not(a>=3 and b>=1) else ()) + ((2,) if (a>=2 and b>=1) or(a==0 and b==0) else ())
def series(r,start,clip=0):
    # each valuation state eventually repeats; exact geometric mass
    seen={}; v=start
    while True:
        k=(pow(r,v,M),min(v,clip))
        if k in seen:break
        seen[k]=v;v+=1
    c=seen[k];L=v-c
    return {k:(F(1,r**a)*F(r**L,r**L-1) if a>=c else F(1,r**a)) for k,a in seen.items()}
def loc(r,start):return {u:w for (u,_),w in series(r,start).items()}
def conv(A,B):
    C=defaultdict(F)
    for a,x in A.items():
        for b,y in B.items():C[a*b%M]+=x*y
    return C
def full():
    A=defaultdict(F)
    for (u,a),x in series(2,0,4).items():
        for (v,b),y in series(3,0,2).items():
            for i in choices(a,b):A[i*u*v%M]+=x*y*rho[a,b]
    O={u:D*x for u,x in conv(loc(5,0),loc(7,0)).items()}
    O[1]+=1-D
    for r in (11,13,17,19):
        z={u:D*x for u,x in loc(r,1).items()};z[1]=z.get(1,F(0))+1
        O=conv(O,z)
    O=conv(O,loc(23,1))
    return sum(x*y for u,x in A.items() for v,y in O.items() if gcd(u*v+1,M)==1)
def finite():
    totals=[F(0),F(0)]; counts=[0,0]
    def visit(j,e,fac):
        if j==len(ps):
            a,b=fac.get(2,0),fac.get(3,0)
            w=rho[min(a,4),min(b,2)]*D**(bool(5 in fac or 7 in fac)+sum(r in fac for r in (11,13,17,19)))/e
            for i in choices(a,b):
                p=i*e+1
                if gcd(p,M)!=1:continue
                totals[0]+=w;counts[0]+=1
                if not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1:continue
                if any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r in fac):continue
                totals[1]+=w;counts[1]+=1
            return
        r=ps[j];a=1 if r==23 else 0
        n=e*r**a
        while n<=E:
            if a:fac[r]=a
            else:fac.pop(r,None)
            visit(j+1,n,fac)
            n*=r;a+=1
        fac.pop(r,None)
    visit(0,1,{})
    return totals,counts
def proj(p,e,r):
    a,b=pow(2,e//r,p),pow(3,e//r,p)
    need(pow(a,r,p)==pow(b,r,p)==1 and (a!=1 or b!=1),'primitive projection')
    return (0,1) if a==1 else (1,next(k for k in range(r) if pow(a,k,p)==b))
def main():
    t=full();(g,h),n=finite()
    need(n==[4079,883],'census')
    A=ceil((t-g+h)*S);need(A==114776859189961052841211,'weighted first moment regenerated')
    targets=((49727,24863,2,1),(53753807,26876903,3,2))
    for p,e,a,b in targets:
        need(e==23**a*47**b and p==2*e+1 and prime(p),'target primality/order shape')
        need(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in [23,47]),'target minimal order')
    dirs={}
    for r in [23,47]:
        d=[proj(p,e,r) for p,e,_,_ in targets];need((d[0][0]*d[1][1]-d[0][1]*d[1][0])%r!=0,'rank2')
        dirs[r]=d
    B=F(A,S); new=1+D*B;old=D
    need(new<old,'strict gain')
    ratio=new/old
    # Independent target q23 projection has b=1/(23²*23³).
    print(json.dumps(dict(scope='conditional inherited B0b/rho and pointwise pooled 5/7 + prior 11..19 caps; arbitrary offsets, index<=2',S=S,finite_e_cutoff=E,generic_head_count=n[0],genuine_head_count=n[1],wheel_weighted_full_ceil=ceil(t*S),generic_head_floor=floor(g*S),genuine_head_ceil=ceil(h*S),first_moment_upper_S=A,targets=targets,dirs=dirs,old_multiplier=str(old),new_multiplier=str(new),ratio=str(ratio),strict_reduction=str(1-ratio),q23_pair_upper=str(new/23**5)),indent=2))
if __name__=='__main__':main()
