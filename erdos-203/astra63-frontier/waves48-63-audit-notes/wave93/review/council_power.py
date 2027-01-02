#!/usr/bin/env python3
"""Peer verification of exact fixed-period gcd factorizations in power.log.
Independent arithmetic: divide gcd by reported factors, sieve, enumerate divisors.
"""
import json, re
from pathlib import Path
from math import isqrt, lcm, prod
from fractions import Fraction
def require(ok):
    if not ok: raise ValueError("factor or order mismatch")

log = (Path(__file__).resolve().parent/'power.log').read_text()
claims = [(int(L),int(bits),int(count),Fraction(pm),Fraction(j),{int(k):v for k,v in json.loads(F).items()})
          for L,bits,count,pm,j,F in re.findall(r'^COMPLETE_GCD (\d+) (\d+) (\d+) (\S+) (\S+) [^\n]+\nFACTORS (\{[^\n]+\})$', log, re.M)]
require([x[0] for x in claims] == [55440,65520])
upper=max(p for _,_,_,_,_,F in claims for p in F)
prime=bytearray(b'\x01')*(upper+1); prime[:2]=b'\x00\x00'
for k in range(2,isqrt(upper)+1):
    if prime[k]: prime[k*k::k]=b'\x00'*((upper-k*k)//k+1)
for L,bits,count,pm,j,F in claims:
    a,b=2**L-1,3**L-1
    while b: a,b=b,a%b
    G=a
    require(G.bit_length()==bits and len(F)==count)
    remainder=G
    for p,e in F.items():
        require(p>=5 and prime[p] and type(e) is int and e>0)
        for _ in range(e):
            remainder,r=divmod(remainder,p)
            require(r==0)
        require(remainder%p)
    require(remainder==1 and prod(p**e for p,e in F.items())==G)
    divisors=sorted(d for d in range(1,L+1) if L%d==0)
    rows=[]
    for p in F:
        o2=next(d for d in divisors if pow(2,d,p)==1)
        o3=next(d for d in divisors if pow(3,d,p)==1)
        k=lcm(o2,o3)
        require(L%k==0 and (p-1)%k==0)
        rows.append((p,o2,o3,k))
    pm_actual=sum((Fraction(1,p-1) for p,*_ in rows),Fraction())
    j_actual=sum((Fraction(1,k) for _,_,_,k in rows),Fraction())
    require((pm_actual,j_actual)==(pm,j))
    print(f'L={L}, gcd bits={bits}, prime factors={count}, sum 1/(p-1)={pm_actual}, sum 1/joint={j_actual}, excess 1/joint-1={j_actual-1}; all exact PASS')
print('No exclusion; full sums are >=1; no actual-prime simultaneous coverage established.')
