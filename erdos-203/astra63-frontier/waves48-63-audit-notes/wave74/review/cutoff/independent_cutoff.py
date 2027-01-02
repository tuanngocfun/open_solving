#!/usr/bin/env python3
"""Verify every exact order factorization, rank cutoff-free charge bounds and CRT components.
Uses separate multiplicative orders for 2 and 3, and independently derives component partitions."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod, ceil
from pathlib import Path
import json,sys

def require(test,msg):
    if not test: raise ValueError(msg)
def prime(p):
    return type(p) is int and p>=2 and all(p%i for i in range(2,isqrt(p)+1))
def prime_divs(n):
    r=2
    while r*r<=n:
        if n%r==0:
            yield r
            while n%r==0: n//=r
        r+=1
    if n>1: yield n
def order(a,p,e):
    require(pow(a,e,p)==1,"factor not dividing given power")
    for r in prime_divs(e):
        while e%r==0 and pow(a,e//r,p)==1: e//=r
    return e
def components(ks):
    remaining=list(ks); groups=[]
    while remaining:
        group=[remaining.pop()]
        while True:
            joined=[k for k in remaining if any(gcd(k,x)>1 for x in group)]
            if not joined: break
            for k in joined: remaining.remove(k)
            group.extend(joined)
        groups.append(sorted(group))
    return sorted(groups)
def main(path):
    expected={5:311,7:879,11:2923,13:9933,17:12026,19:14772}
    rows=json.loads(Path(path).read_text()); require([(r['q'],r['cutoff']) for r in rows]==list(expected.items()),"configuration")
    cnt=0
    for row in rows:
        q,X=row['q'],row['cutoff'];Q=q*q; t=ceil(F(X,Q)); pool={}
        require([e for e,_ in row['orders']]==list(range(Q,X,Q)),"order range")
        for e,fac in row['orders']:
            cnt+=1
            require(len(set(p for p,_ in fac))==len(fac),"duplicates")
            require(all(prime(p) and type(a) is int and a>=1 for p,a in fac),"factor primality")
            require(prod(p**a for p,a in fac)==gcd(2**e-1,3**e-1),"factor product")
            for p,_ in fac:
                j=lcm(order(2,p,e),order(3,p,e))
                if j%Q: continue
                a,b=pow(2,j//Q,p),pow(3,j//Q,p)
                if pow(a,q,p)==1: r=None
                else:
                    rs=[r for r in range(Q) if pow(a,r,p)==b]
                    require(len(rs)==1,"unique slope")
                    r=rs[0]
                entry=(j//Q,r)
                require(p not in pool or pool[p]==entry,"order consistent")
                pool[p]=entry
        good={p:k for p,(k,r) in pool.items() if r is not None and r%q in (0,1)}
        print("q",q,"t",t,"low G12",good)
        for name,ks in [('ANY_D2',sorted(k for k,r in pool.values())),('G1G2',sorted(good.values()))]:
            comps=components(ks)
            charges=[sum((F(1,k) for k in comp),F(0)) for comp in comps]
            C=sum(charges,F(0)); parts=prod(max(F(0),1-c) for c in charges)
            count=len(ks)+ceil((q-1-C)*t)
            print(" ",name,comps,"union",C,"CRT uncovered",parts,"baseline_min",count)
            if len(comps)>1 and parts>max(F(0),1-C):
                print(" ",name,"strict CRT gain",parts-max(F(0),1-C))
        if q==13:
            require(good=={4057:2,28393:42,15887:47} and t==59,"q13 premises")
            a=F(1,2)+F(1,42)+F(677,59)
            b=sum((F(1,k) for k in good.values()),F(0))+F(46,94)+F(630,59)
            require(a<12 and b<12,"q13 strict")
            print(" q13 K<=679 contradiction gaps",12-a,12-b)
        if q==17:
            require(good=={6359:11,13873:24} and t==42,"q17 premises")
            # The top-digit cofactor lemma r!=q applies to escape fibers modulo q².
            # Required extra multiples: r=11 forces >=10 k multiples of 11 (>=44);
            # r=2 from k=24 forces >=1 extra k multiple of 8 (>=48).
            # The extra chosen sets can be disjoint, or share one selected row.
            bounds={
                'none':F(669,42),
                'only11':F(1,11)+F(10,44)+F(658,42),
                'only24':F(1,24)+F(1,48)+F(667,42),
                'both_disjoint':F(1,11)+F(1,24)+F(10,44)+F(1,48)+F(656,42),
                'both_shared':F(1,11)+F(1,24)+F(1,88)+F(9,44)+F(657,42)}
            for k,v in bounds.items():
                require(v<16,"q17 contradiction")
                print(" q17 K<=669",k,"bound",v,"strict gap",16-v)
            print(" q17 K>=670 proved; K=670 not excluded by these estimates")
    require(cnt==192,"total")
    print("PASS all 192 exact products and prime factors; separate orders; independently derived CRT partitions and q13/q17 arithmetic")
if __name__=='__main__':main(sys.argv[1])
