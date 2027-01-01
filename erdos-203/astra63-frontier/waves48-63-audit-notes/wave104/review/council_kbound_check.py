from math import gcd,lcm
from collections import Counter
from fractions import Fraction
from itertools import product
import json
# Direct residue arrays on torus, then conditional counts.
checks=0
for p in [5,7,11,13,17,19,23,29,31]:
 a=next(i for i in range(1,p) if pow(2,i,p)==1)
 b=next(i for i in range(1,p) if pow(3,i,p)==1)
 e=lcm(a,b)
 for M in range(1,13):
  L=lcm(M,e); d=gcd(M,e)
  for i,j in product(range(M),repeat=2):
   labelled=Counter(pow(2,u,p)*pow(3,v,p)%p for u in range(i,L,M) for v in range(j,L,M))
   t=(L//M)**2; representative=pow(2,i,p)*pow(3,j,p)%p
   for r in range(1,p):
    # Only targets in image H of order e.
    if pow(r,e,p)!=1: continue
    pred=Fraction(d,e) if pow(r,e//d,p)==pow(representative,e//d,p) else 0
    got=Fraction(labelled[r],t)
    if pred != got: raise ValueError((p,e,M,i,j,r,pred,got))
    checks+=1
# Explicit density reversal: p=73, 2 order9, 3 order12 => e=36, density 1/36 > 1/73.
# Smallest simple concrete p=13 has ord2=12, ord3=3, e=12 so 1/e>1/p.
# Cover finite grid by one prime per point and single common CRT parameter.
points=[2**a*3**b for a,b in product(range(3),range(3))]
def isprime(n):
 return n>1 and all(n%d for d in range(2,int(n**.5)+1))
primes=[]
n=max(points)+1
while len(primes)<len(points):
 if isprime(n): primes.append(n)
 n+=1
m=0; mod=1
for x,p in zip(points,primes,strict=True):
 r=-pow(x,-1,p)%p
 m+=mod*((r-m)*pow(mod,-1,p)%p)
 mod*=p
crt_checks=sum((x*m+1)%p==0 for x,p in zip(points,primes,strict=True))
if crt_checks!=len(points):raise ValueError(crt_checks)
print(json.dumps({'conditional_density_checks':checks,'crt_singleton_points':len(points),'crt_checks':crt_checks,'primes':primes,'m':m,'sum_1_over_p':str(sum(Fraction(1,p) for p in primes))},indent=2))
