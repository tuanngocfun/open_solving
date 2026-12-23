from math import gcd,isqrt,prod
from fractions import Fraction as F

def require(b,msg):
 if not b: raise ValueError(msg)
def isprime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def prime_support(n):
 o=[];d=2
 while d*d<=n:
  if n%d==0:
   o.append(d)
   while n%d==0:n//=d
  d+=1
 if n>1:o.append(n)
 return o
def joint(p,L):
 return next(e for e in range(1,L+1) if not L%e and pow(2,e,p)==pow(3,e,p)==1)
base_orders={}
for L in (6,12,18,24):
 g=gcd((1<<L)-1,3**L-1); pp=prime_support(g)
 ee=[joint(p,L) for p in pp]
 require(all(isprime(p) and p>3 for p in pp),'base prime')
 require(sum(F(1,e) for e in ee)<1,'base cover not excluded')
 base_orders[L]=ee
 print('base',L,pp,ee,str(sum(F(1,e) for e in ee)))
# Independent enumeration of wheel-admissible p=1+2qh: include wheel primes themselves.
# Verify actual lower product comparison for 4 reported power examples and 4 gcd examples.
for L,q,expect_power in ((6,7,True),(12,43,True),(18,349,True),(24,2791,True),(6,5,False),(12,5,False),(18,5,False),(24,7,False)):
 require(isprime(q) and L%q and q>2,'invalid prime extension')
 p=1; h=0; rows=[]
 while len(rows)<q:
  h+=1; a=1+2*q*h
  if all(a==r or gcd(a,r)==1 for r in (3,5,7,11,13,17,19)):rows.append(a)
 P=prod(rows); A=(1<<(q*L))-1; G=gcd(A,pow(3,q*L)-1)
 # Remove G0 support by a single saturated gcd power: G0^bit_length(G) has sufficiently high valuations.
 G0=gcd((1<<L)-1,3**L-1)
 R=G//gcd(G,pow(G0,G.bit_length(),G))
 require(P>R,'gcd-wheel')
 if expect_power:require(P>A,'power-wheel')
 print('extension',L,q,'power',P>A,'gcd',P>R,'residue_bits',R.bit_length(),'product_bits',P.bit_length())
# Uniform proof checks
for q in range(1000,1100):
 if q%3 and q%5:
  require(sum(gcd(1+2*q*h,15)==1 for h in range(15))==8,'residue count')
require(9**1000>8**1000*2000**8,'base strict')
require(8*1001**8<9*1000**8,'induction strict')
print('all exact checks PASS')
