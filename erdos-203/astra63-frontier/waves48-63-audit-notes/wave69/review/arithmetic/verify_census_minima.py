#!/usr/bin/env python3
"""Independently verify slope-minimum witness primes/orders, exact rational sums.
This checks emitted witnesses; no independent minimality claim beyond the C++ sieve.
"""
from fractions import Fraction
from math import gcd,lcm,isqrt
from pathlib import Path
from sys import argv

def req(b,msg):
    if not b: raise ValueError(msg)

def is_prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def order(a,p):
    n=p-1; f=n; ds=[]
    for d in range(2,isqrt(f)+1):
        if f%d==0:
            ds.append(d)
            while f%d==0: f//=d
        if f==1: break
    if f>1: ds.append(f)
    for d in ds:
        while n%d==0 and pow(a,n//d,p)==1: n//=d
    return n

L=Path(argv[1]).read_text().splitlines()[1:]
count=0
for i in range(0,len(L),3):
    q=int(L[i].split()[1]); q2=q*q
    a=[list(map(int,x.split(':'))) for r in L[i+1:i+3] for x in r.split()[1:]]
    missing=[]; s=Fraction(0); seen=set()
    req(len(a)==2*q,'wrong number of slopes')
    for g in range(2):
        for b in range(q):
            e,p=a[g*q+b]
            if p<0:
                missing.append((g+1,b)); continue
            req(is_prime(p) and 3<p<=5_000_000,f'bad p:{p}')
            req(lcm(order(2,p),order(3,p))==e and e%q2==0,f'bad e:{p}')
            u=pow(2,e//q2,p); v=pow(3,e//q2,p)
            req(pow(u,q,p)!=1 and pow(u,g+q*b,p)==v,f'bad normal:{p}')
            m=6*p-1
            req(m>0 and gcd(m,6)==1 and (m+1)%p==0 and gcd(m,p)==1,f'bad multiplier:{p}')
            req(p not in seen,f'duplicate witness prime:{p}'); seen.add(p)
            s+=Fraction(1,e); count+=1
    print('q=',q,'missing=',missing,'exact_sum_available=',s,'float=',float(s))
for p,expected in [(23,11),(601,75),(20231,2023),(16607,8303)]:
    req(is_prime(p),'counterexample nonprime')
    e=lcm(order(2,p),order(3,p)); m=6*p-1;req(e==expected and e%2==1 and m>0 and gcd(m,6)==1 and gcd(m,p)==1 and (m+1)%p==0,'counterexample failed')
    print('odd_order_counterexample',p,e,m,gcd(m,6),pow(2,e,p),pow(3,e,p))
print('PASS verified distinct minimum-period witnesses:',count)
