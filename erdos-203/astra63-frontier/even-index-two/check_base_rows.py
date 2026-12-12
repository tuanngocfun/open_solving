"""Exact {2,3} added base census. Independent of other files."""
from fractions import Fraction as F
from math import isqrt
def prime(p):return all(p%r for r in range(2,isqrt(p)+1))
A=sorted(2**a*3**b for a in range(2,23) for b in range(1,15) if 2**a*3**b<=4_000_000)
res=[]
for e in A:
 p=2*e+1
 if prime(p) and all(pow(g,e,p)==1 for g in (2,3)) and all(any(pow(g,e//r,p)!=1 for g in (2,3)) for r in (2,3)):
    res.append((p,e))
print('p,e', res)
for cap in (50000,4_000_000):
 rows=[e for p,e in res if e<=cap]
 s=sum(F(1,e) for e in rows)
 print('through',cap,len(rows),'sum',s,float(s))
tail=F(1,4)-sum(F(1,e) for e in A)
print('above 4M trivial geometric',tail,float(tail))
