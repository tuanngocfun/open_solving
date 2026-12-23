#!/usr/bin/env python3
"""Actual rank-2 target witness against first-moment->L∞ clipping transfer."""
from math import lcm,prod,gcd,isqrt
from fractions import Fraction as F
import json, pathlib
Q=23
A=[(5,4),(7,6),(13,12),(17,16),(19,18),(37,36),(73,36),(97,48)]
C=[(47,23),(139,138),(277,276),(829,828),(1657,828),(3313,1656)]
T=[(4003,4002),(22679,11339)]
def need(c,m):
    if not c:raise ValueError(m)
def factors(n):
    out=[]
    for r in range(2,isqrt(n)+1):
        if n%r==0:
            out.append(r)
            while n%r==0:n//=r
    if n>1:out.append(n)
    return out
for p,e in A+C+T:
    need(p>3 and not any(p%d==0 for d in range(2,isqrt(p)+1)),f"prime {p}")
    need(pow(2,e,p)==pow(3,e,p)==1,f"order identity {p}")
    need(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factors(e)),f"order min {p}")
    need((p-1)//e<=2,f"index {p}")
def line(p,e,offset=1):
    a,b=pow(2,e//Q,p),pow(3,e//Q,p)
    return {(x,y) for x in range(Q) for y in range(Q) if pow(a,x,p)*pow(b,y,p)%p==offset}
L=lcm(*(e for p,e in A+C+T))
k=(L//Q)*pow(L//Q,-1,Q)%L
need(k%Q==1 and k%(L//Q)==0,"CRT exponents")
R=[(6,1)]+[(p,1) for p,e in A]+[(p,p-1) for p,e in C]+[(p,-pow(pow(2,k,p),-1,p)%p) for p,e in T]
N=prod(p for p,r in R)
m=sum(r*(N//p)*pow(N//p,-1,p) for p,r in R)%N
need(gcd(m,6)==1 and all(m%p==r for p,r in R),"CRT m")
need(all((pow(2,k,p)*m+1)%p==0 for p,e in T),"actual pair hits")
need(all((m+1)%p!=0 for p,e in A),"base zero survives")
Ls=[line(p,e) for p,e in C];B=set().union(*Ls)
need(len(B)==133 and all(len(x)==Q for x in Ls),"six concurrent lines")
need((1,0) not in B,"target point outside clipped union")
TT=[]
for p,e in T:
    # Raise equation to e/Q, with harmless unit scale from k's CRT lift:
    # coordinate (x,y) modulo Q corresponds to exponent (L/Q)*inv(L/Q) times (x,y).
    c=pow(-pow(m,-1,p)%p,e//Q,p)
    U=pow(2,e//Q,p);V=pow(3,e//Q,p)
    TT.append({(x,y) for x in range(Q) for y in range(Q) if pow(U,x,p)*pow(V,y,p)%p==c})
need(TT[0]&TT[1]=={(1,0)},"target rank2 point")
z=F(len(B),Q*Q);delta=F(3,20)
need(z>delta,"clipping saturates")
f=F(1,1)/(1-delta)
raw=sum((F(1,e) for p,e in C),F(0))
result=dict(rows=C,target=T,L=L,k=k,m=m,slopes=[next(y for x,y in xset if x==1) for xset in Ls],target_point=[1,0],union_points=len(B),uniform_head_first_moment=str(raw),conditional_alpha=str(z),pointwise_derivative=str(f))
path=pathlib.Path(__file__).with_name("alpha_index2_5m.json")
if path.exists():
    bound=F(json.loads(path.read_text())["rows"][0]["total_upper"],10**24)
    need(bound<delta,"all-index2 sum < delta")
    result["all_index2_alpha23_upper"]=str(bound)
    need(F(1,1)/(1-bound)<f,"purported bound fails")
print(json.dumps(result,indent=2))
