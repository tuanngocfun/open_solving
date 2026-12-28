#!/usr/bin/env python3
"""Independent exact arithmetic from the low-order certificate and regenerated finite census."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, prod
from pathlib import Path
import json

def require(c, m):
    if not c: raise ValueError(m)
def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def divisors(n):
    fs=[]
    for d in range(2,isqrt(n)+1):
        if n%d==0 and prime(d): fs.append(d)
    # residual prime may exceed sqrt; retain prime n after all reductions
    rem=n
    for d in fs:
        while rem%d==0: rem//=d
    if rem>1: fs.append(rem)
    return fs
def ceil(v): return -(-v.numerator//v.denominator)
def floor(v): return v.numerator//v.denominator

def main():
    p=argparse.ArgumentParser()
    p.add_argument('certificate',type=Path); p.add_argument('summary',type=Path); p.add_argument('--hits',type=Path)
    a=p.parse_args(); cert=json.loads(a.certificate.read_text()); summary=json.loads(a.summary.read_text())
    qs=[5,7,11,13,17,19]; xs=[311,879,2923,9933,12026,14772]
    require([(r['q'],r['cutoff']) for r in cert]==list(zip(qs,xs)), 'certificate config')
    orders=0
    for row in cert:
        q,X=row['q'],row['cutoff']; Q=q*q; t=ceil(F(X,Q)); s=summary['primes_q'][str(q)]
        require([n for n,_ in row['orders']]==list(range(Q,X,Q)), 'order range')
        pool={}
        for e,fac in row['orders']:
            orders+=1
            require(len({p for p,_ in fac})==len(fac), 'duplicate factor')
            require(all(type(p) is int and type(v) is int and p<=50000000 and prime(p) and v>=1 for p,v in fac),'factor primality')
            require(prod(p**v for p,v in fac)==gcd(2**e-1,3**e-1),'factor product')
            for p,_ in fac:
                o=e
                for d in divisors(e):
                    while o%d==0 and pow(2,o//d,p)==pow(3,o//d,p)==1: o//=d
                if o%Q: continue
                x,y=pow(2,o//Q,p),pow(3,o//Q,p)
                if pow(x,q,p)==1: slope=None
                else:
                    match=[i for i in range(Q) if pow(x,i,p)==y]
                    require(len(match)==1,'slope')
                    slope=match[0]
                value=(o//Q,slope)
                require(p not in pool or pool[p]==value,'order consistency')
                pool[p]=value
        g12={p:k for p,(k,r) in pool.items() if r is not None and r%q in (0,1)}
        ks=sorted(g12.values()); C=sum(map(lambda k:F(1,k),ks),F(0))
        require(all(k<t for k in ks),'known order bound')
        B=sum((F(1,k) for k in ks[:2*q]),F(0))+F(max(0,2*q-len(ks)),t)
        K=len(ks)+ceil((q-1-C)*t)
        require(B==F(s['cert192_g12_bound_num'],s['cert192_g12_bound_den'])<1,'g12 bound')
        require(K==s['cert192_kmin_dual'],'Kmin')
        peeled=K
        if q==13:
            require(g12=={4057:2,28393:42,15887:47} and K==679 and t==59,'q13 premises')
            no_p=F(1,2)+F(1,42)+F(677,59)
            with_p=C+F(46,94)+F(630,59)
            require(no_p<12 and with_p<12,'q13 strict split')
            print('q13 minimal cover <=679: absent bound',no_p,'present bound',with_p)
            peeled+=1
        if q==11:
            require(sorted(k for k,_ in pool.values())==[2,6,10,11,12,12],'q11 CRT pool')
            ca=sum((F(1,k) for k in (2,6,10,12,12)),F(0)); cb=F(1,11)
            require(ca==F(14,15) and (1-ca)*(1-cb)==F(2,33),'CRT component')
            print('q11 CRT components total',ca+cb,'uncovered lower',(1-ca)*(1-cb))
        require(peeled==s['cert192_kmin_dual_peeled'],'peeled Kmin')
        print('q',q,'known',ks,'B',B,'Kmin',K,peeled)
    require(orders==192,'total orders')
    print('PASS 192 exact factor products, six exact bounds and q13 split')
    if a.hits:
        counts=defaultdict(Counter); odds=defaultdict(Counter); best=defaultdict(dict); seen=set()
        for l in a.hits.read_text().splitlines():
            if not l.startswith('H '): continue
            _,q,p,e,r=l.split();q,p,e,r=map(int,(q,p,e,r)); Q=q*q
            require(q in qs and e%Q==0 and (p-1)%e==0 and r%q in(0,1) and 0<=r<Q and (q,p) not in seen,'hit row')
            seen.add((q,p)); k=e//Q; counts[q][k]+=1
            if k%2: odds[q][k]+=1
            best[q][r]=min(k,best[q].get(r,k))
        require(len(seen)==summary['total_g12_hits']==75249,'hit total')
        S=10**30; R=10**9
        def bracket(c):
            return F(sum(S*n//k for k,n in c.items()),S),F(sum((S*n+k-1)//k for k,n in c.items()),S)
        for q in qs:
            s=summary['primes_q'][str(q)]
            k1=sum((F(1,k) for k in best[q].values()),F(0))
            lo,hi=bracket(counts[q]); olo,ohi=bracket(odds[q])
            require(len(best[q])==2*q and k1==F(int(s['k1_exact_num']),int(s['k1_exact_den'])),'K1')
            require(sum(counts[q].values())==s['g12_hits'] and sum(odds[q].values())==s['g12_odd_hits'],'counts')
            for x,y,field,fn in [(lo,hi,'kinf_floor_1e9',floor),(lo,hi,'kinf_ceil_1e9',ceil),(olo,ohi,'odd_floor_1e9',floor),(olo,ohi,'odd_ceil_1e9',ceil)]:
                require(fn(R*x)==fn(R*y)==s[field],field)
            require(ceil(R*k1)==s['k1_ceil_1e9'],'K1ceil')
            require(floor(R*(1-k1/F(q-1)))==s['k1_farkas_gap_floor_1e9'],'K1gap')
            require(floor(R*(1-F(s['kinf_ceil_1e9'],R*(q-1))))==s['kinf_farkas_gap_lower_floor_1e9'],'Kinf gap')
            print('q',q,'finite aggregate PASS',sum(counts[q].values()),sum(odds[q].values()),s['odd_floor_1e9'])
        print('PASS six live-census aggregate comparisons')
if __name__=='__main__': main()
