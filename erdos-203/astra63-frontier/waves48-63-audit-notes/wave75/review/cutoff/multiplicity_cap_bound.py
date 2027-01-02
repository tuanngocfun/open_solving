#!/usr/bin/env python3
"""Cutoff-free necessary cardinality bound for pure exact depth>=2 G1/G2 covers.
Run with the pinned Wave72 low-order certificate JSON path. No new factorization
is assumed beyond the original certificate. For tail k in a finite interval,
distinct prime divisors p of gcd(2^(q²k)-1,3^(q²k)-1) with exact joint order
q²k satisfy p>=q²k+1. Use this to upper bound multiplicity exactly.
All larger k are allowed unbounded multiplicity; greedy reciprocal charge gives
an upper bound. This ignores cofactor and slope constraints on the new tail,
so cannot strengthen claims beyond the restricted G1/G2 model.
"""
from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from collections import Counter
import json,sys

def require(c,msg):
    if not c: raise ValueError(msg)
def prime(p):
    return type(p) is int and p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def joint_order(p,e):
    # Enumerate all divisors of e; the first simultaneous exponent is exact.
    divisors=set()
    for d in range(1,isqrt(e)+1):
        if e%d==0:
            divisors.update((d,e//d))
    for d in sorted(divisors):
        if pow(2,d,p)==pow(3,d,p)==1:
            return d
    raise ValueError('no joint order divides e')

def exact_low(row):
    q,X=row['q'],row['cutoff'];Q=q*q;pool={}
    require([i for i,_ in row['orders']]==list(range(Q,X,Q)), 'order range')
    for e,fs in row['orders']:
        require(len({p for p,_ in fs})==len(fs) and all(prime(p) and type(a) is int and a>0 for p,a in fs), 'factor list')
        require(prod(p**a for p,a in fs)==gcd((1<<e)-1,3**e-1), 'exact gcd')
        for p,_ in fs:
            j=joint_order(p,e)
            if j%Q: continue
            k=j//Q; a,b=pow(2,k,p),pow(3,k,p)
            if pow(a,q,p)==1: continue
            # q-th power distinguishes normalized slope 0 or 1 mod q directly.
            if pow(b,q,p) in {1,pow(a,q,p)}:
                require(p not in pool or pool[p]==k, 'inconsistent order')
                pool[p]=k
    return sorted(pool.values())

def prime_capacity(q,k):
    e=q*q*k; g=gcd((1<<e)-1,3**e-1)
    cap=0; floor=1
    while floor*(e+1)<=g:
        floor*=e+1
        cap+=1
    require(floor<=g<floor*(e+1), 'capacity bracket')
    return cap,g

def charge_at(N,pool,last):
    retained=min(N,len(pool))
    return sum((F(1,k) for k in pool[:retained]),F(0))+F(N-retained,last+1)

def main(path):
    rows=json.loads(Path(path).read_text());require(sum(len(r['orders']) for r in rows)==192,'192 orders')
    print('All distinct exact-low G1/G2 primes and additional order multiplicity bounds from exact GCDs:')
    expected={5:[],7:[],11:[],13:[2,42,47],17:[11,24],19:[]}
    for row in rows:
        q,X=row['q'],row['cutoff'];t=(X+q*q-1)//(q*q);ks=exact_low(row); require(ks==expected[q], 'independent low list')
        caps=[]; last=t+7; pool=list(ks)
        for k in range(t,last+1):
            cap,g=prime_capacity(q,k);caps.append((k,cap,g.bit_length()));pool.extend([k]*cap)
        pool.sort()
        N=0
        while charge_at(N,pool,last)<q-1:
            N+=1
        require(charge_at(N-1,pool,last)<q-1<=charge_at(N,pool,last),'strict boundary')
        print(f'q={q} t={t} low={ks} caps(k,count,gcd_bits)={caps} K>={N} gap_at_{N-1}={q-1-charge_at(N-1,pool,last)} excess_at_{N}={charge_at(N,pool,last)-(q-1)}')
    print('PASS')
if __name__=='__main__':main(sys.argv[1])
