#!/usr/bin/env python3
"""Check W91 prior22 (helpers adapted from W86 direction_extra_a.py) with complete prime stripping and residual AP caps."""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
F=Fraction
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

def sieve_check(residual):
    if residual==1:return
    a=bytearray([1])*(LIMIT+1)
    for p in range(2,math.isqrt(LIMIT)+1):
        if a[p]:
            a[p*p::p]=bytes((LIMIT-p*p)//p+1)
    for p in range(2,LIMIT+1):
        if a[p]:need(residual%p!=0,f"missed small factor {p}")

def main():
    here=Path(__file__).resolve().parent
    pa=argparse.ArgumentParser()
    pa.add_argument('census',type=Path)
    pa.add_argument('--out',type=Path,default=here/'direction.json')
    args=pa.parse_args()
    targets=json.loads((here/'cohort.json').read_text())['prior22']
    need(len(targets)==len(set(targets))==22,'cohort')
    gs={}
    raw=(here/'realgcd.tsv').read_bytes()
    for row in raw.splitlines():
        L,h=row.split();L=int(L)
        need(L not in gs,'duplicate')
        gs[L]=int(h,16)
    need(set(gs)==set(targets),'target equality')
    data=args.census.read_bytes()
    sha=hashlib.sha256(data).hexdigest()
    need(sha=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census')
    census=defaultdict(dict)
    for line in data.splitlines():
        L,p,e=map(int,line.split())
        if L in gs:
            need(5<=p<=LIMIT and p not in census[L],'prime key')
            census[L][p]=e
    reports=[];product=1
    for L in targets:
        G=r=gs[L]
        need(G>0 and census[L],'positive G and inventory')
        verified=[]
        for p,e in sorted(census[L].items()):
            need(exact_order(p,L)==e and L%e==0,'order')
            v=0
            while r%p==0:r//=p;v+=1
            need(v>0 and pow(2,L,p**v)==pow(3,L,p**v)==1,'valuation')
            need(not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'exact valuation')
            verified.append((p,e,v))
        need(math.prod(p**v for p,e,v in verified)*r==G,'rebuild')
        product*=r
        bins=partition(r,L)
        M,(total,known,q,k,n,ps,tail)=bestbound(L,verified,bins)
        rec=dict(L=L,gcd_hex=hex(G),residual_hex=hex(r),known=verified,bins=bins,global_known_mass=str(M),bound=str(total),directional_known=str(known),q=q,k=k,normal=n,selected_primes=ps,tail=str(tail),margin=str(1-total),passed=total<1)
        reports.append(rec)
        print(L,len(verified),len(bins),total,total<1,flush=True)
    sieve_check(product)
    result=dict(census_sha256=sha,gcd_sha256=hashlib.sha256(raw).hexdigest(),rows=reports)
    args.out.write_text(json.dumps(result,separators=(',',':'))+'\n')
    need(all(r['passed'] for r in reports),'HOLD: see per-period flags')
if __name__=='__main__':main()
