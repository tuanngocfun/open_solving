from pathlib import Path
from math import gcd,isqrt
from fractions import Fraction as F
import json
from sympy import factorint
def need(c,m):
 if not c: raise ValueError(m)
def prime(p):
 return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def divisors(n):
 return sorted({d for i in range(1,isqrt(n)+1) if n%i==0 for d in (i,n//i)})
def main():
 for L in [144144,648648,840840]:
  rem=gcd((1<<L)-1,pow(3,L)-1); full=rem; rows={}
  for e in divisors(L):
   f=gcd(rem,gcd((1<<e)-1,pow(3,e)-1))
   if f==1:continue
   for p in factorint(f):
    p=int(p);need(prime(p),f'prime {p}');need(p not in rows and p>3,'unique')
    need(pow(2,e,p)==pow(3,e,p)==1,'order');need(all(pow(2,d,p)!=1 or pow(3,d,p)!=1 for d in divisors(e) if d<e),'minimal')
    rows[p]=e
    while rem%p==0:rem//=p
  need(rem==1,'cofactor')
  total=sum((F(1,e) for e in rows.values()),F(0))
  need(total<1,f'no density exclusion {L} {total}')
  print(json.dumps(dict(L=L,n=len(rows),maxp=max(rows),gcd_hex=hex(full),rows=sorted(rows.items()),cofactor=rem,upper=str(total),deficit=str(1-total))),flush=True)
if __name__=='__main__':main()
