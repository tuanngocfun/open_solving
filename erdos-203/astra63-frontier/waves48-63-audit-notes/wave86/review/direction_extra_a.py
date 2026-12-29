#!/usr/bin/env python3
"""Check three fixed GE100 periods with complete prime stripping and residual AP caps."""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
F=Fraction
TARGETS=(10824660,10381140,10214820)
LIMIT=22_000_000
Q=(2,3,5,7,11,13,17,19,23)

def need(ok,msg):
    if not ok: raise ValueError(msg)

def divisors(n):
    result=[]
    for d in range(1,math.isqrt(n)+1):
        if n%d==0:
            result.append(d)
            if d*d!=n: result.append(n//d)
    return sorted(result)

def prime_factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out

def exact_order(p,L):
    need(p>=2 and prime_factors(p)==[p],"prime")
    e=math.gcd(L,p-1)
    need(pow(2,e,p)==pow(3,e,p)==1,"order initial")
    for f in prime_factors(e):
        while e%f==0 and pow(2,e//f,p)==pow(3,e//f,p)==1:e//=f
    need(all(not(pow(2,e//f,p)==pow(3,e//f,p)==1) for f in prime_factors(e)),"order min")
    return e

def direction(p,e,q):
    a=pow(2,e//q,p);b=pow(3,e//q,p)
    if a==1:
        need(b!=1 and pow(b,q,p)==1,"vertical order")
        return (0,1)
    need(pow(a,q,p)==1,"horizontal order")
    candidates=[j for j in range(q) if pow(a,j,p)==b]
    need(len(candidates)==1,"unique direction")
    return (1,candidates[0])

def partition(R,L):
    rem=R; bins=[]
    for d in divisors(L):
        if rem==1: break
        g=math.gcd(rem,pow(2,d,rem)-1,pow(3,d,rem)-1)
        if g==1: continue
        h=1
        while True:
            z=math.gcd(rem,g)
            if z==1:break
            h*=z;rem//=z
        # Every prime is > LIMIT and in residue 1 mod lcm(d,2).
        step=math.lcm(d,2); first=1+step*(1+(LIMIT-1)//step)
        c=0;product=1
        while product*(first+c*step)<=h:
            product*=first+c*step;c+=1
        need(c>0,"nontrivial bin requires a prime")
        bins.append({"d":d,"c":c,"bin_hex":hex(h),"first":first,"step":step})
    need(rem==1 and math.prod(int(x["bin_hex"],16) for x in bins)==R,"residual partition")
    return bins

def bestbound(L,pe,bins):
    M=sum((F(1,e) for p,e,v in pe),F(0))
    best=None
    for q in Q:
        if L%q:continue
        groups=defaultdict(list)
        for p,e,v in pe:
            if e%q==0:groups[direction(p,e,q)].append((e,p))
        for n,grp in groups.items():
            grp.sort()
            W=sum((F(1,e) for e,p in grp),F(0));s=F(0)
            for k,(e,p) in enumerate(grp[:q-1],1):
                s+=F(1,e)
                B=M-W+F(q,q-k)*(W-s)
                tail=sum((F(x["c"],x["d"]) if x["d"]%q else F(q*x["c"],(q-k)*x["d"]) for x in bins),F(0))
                row=(B+tail,B,q,k,n,tuple(p for e,p in grp[:k]),tail)
                if best is None or row<best:best=row
    need(best is not None,"no direction")
    return M,best

def main():
    pa=argparse.ArgumentParser()
    for name in ("direct","modular","census","out"):
        pa.add_argument("--"+name,required=True,type=Path)
    a=pa.parse_args()
    gd={}; factor=defaultdict(dict); rem={}
    for line in a.direct.read_text().splitlines():
        r,L,h,*v=line.split();L=int(L)
        if r=="G":need(L not in gd,"duplicate G");gd[L]=int(h,16)
        elif r=="R":need(L not in rem,"duplicate R");rem[L]=int(h,16)
        elif r=="P":
            p=int(h);need(p not in factor[L],"duplicate prime");factor[L][p]=int(v[0])
        else:raise ValueError("row kind")
    modular={}
    for line in a.modular.read_text().splitlines():
        l,g=line.split();l=int(l);need(l not in modular,"duplicate modular row");modular[l]=int(g,16)
    need(gd==modular and set(gd)==set(TARGETS)==set(rem),"GCD routes/targets")
    data=a.census.read_bytes()
    need(hashlib.sha256(data).hexdigest()=="fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d","census hash")
    census=defaultdict(dict)
    for line in data.splitlines():
        l,p,e=map(int,line.split())
        if l in TARGETS:
            need(p not in census[l],"duplicate census prime");census[l][p]=e
    reports=[]
    for L in TARGETS:
        r=rem[L];G=gd[L]
        need(r>0 and math.prod(p**v for p,v in factor[L].items())*r==G,"GCD factorization product")
        need(set(factor[L])==set(census[L]),"prime inventory")
        verified=[]
        for p,v in sorted(factor[L].items()):
            need(p<=LIMIT and v>0 and r%p!=0,"full known stripping")
            e=exact_order(p,L)
            need(e==census[L][p] and L%e==0,"census order")
            need(pow(2,L,p**v)==pow(3,L,p**v)==1,"valuation divisibility")
            need(not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),"exact valuation")
            verified.append((p,e,v))
        bins=partition(r,L)
        M,b=bestbound(L,verified,bins)
        total,known,q,k,n,ps,tail=b
        rec=dict(L=L,gcd_bits=G.bit_length(),gcd_hex=hex(G),residual_hex=hex(r),known_prime_count=len(verified),known=verified,bins=bins,global_known_mass=str(M),bound=str(total),directional_known=str(known),q=q,k=k,normal=n,selected_primes=ps,tail=str(tail),margin=str(1-total),passed=total<1)
        reports.append(rec)
        print(L,len(verified),r,b)
    out={"status":"PASS" if all(x["passed"] for x in reports) else "HOLD","direct_modular_equal":True,"census_equal":True,"rows":reports}
    a.out.write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()
