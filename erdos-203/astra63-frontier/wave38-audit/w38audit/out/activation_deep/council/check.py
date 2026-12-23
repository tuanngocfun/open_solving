#!/usr/bin/env python3
"""Independent integer/rational checks of sparse-support local gain."""
from fractions import Fraction as F
from math import gcd,isqrt
from pathlib import Path
import json
def need(c,m):
    if not c:raise RuntimeError(m)
def isprime(n):
    return n>=2 and all(n%j for j in range(2,isqrt(n)+1))
HERE=Path(__file__).resolve().parent
row=json.loads((HERE.parent/'replay.json').read_text())
S=10**24
pairs=((49727,24863),(53753807,26876903))
for p,e in pairs:
    need(isprime(p), 'not prime')
    need(p-1==2*e and pow(2,e,p)==pow(3,e,p)==1,'wrong order')
    need(all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in (23,47)),'not minimal')
    n=e
    for q in (23,47):
        while n%q==0:n//=q
    need(n==1,'predecessor support')
# Independent power-kernel enumeration: each primitive row has exactly r kernel
# points in F_r², distinct kernel lines meet only at origin.
for r in (23,47):
    K=[]
    for p,e in pairs:
        a,b=pow(2,e//r,p),pow(3,e//r,p)
        points={(i,j) for i in range(r) for j in range(r)
                if pow(a,i,p)*pow(b,j,p)%p==1}
        need(len(points)==r,'rank1 primitive')
        K.append(points)
    need(K[0]&K[1]=={(0,0)},'rank2 fail')
    print('r',r,'independent kernel directions PASS')
d=F(3,20);D=1/(1-d);m=F(row['first_moment_upper_S'],S)
# secant identity: (1+D x) - 1/(1−x) = x (delta−x)/[(1−delta)(1−x)] >=0
for j in range(101):
    x=d*j/100
    need(1+D*x-1/(1-x)==x*(d-x)/((1-d)*(1-x)),'secant')
need(m==F(114776859189961052841211,S)<d,'moment')
ratio=(1+D*m)/D
need(ratio==F(row['ratio'])==1-d+m,'ratio')
need(F(row['q23_pair_upper'])==(1+D*m)/23**5,'pair upper')
print('ratio',ratio,'reduction',1-ratio)
print('PASS: conditional local pair transfer only, no global debit')
