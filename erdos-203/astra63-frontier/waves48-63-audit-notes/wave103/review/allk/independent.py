from math import comb,gcd,isqrt
from fractions import Fraction
import itertools,json
def require(cond,msg):
 if not cond:raise RuntimeError(msg)
def cols(c,d,w,e,p=None):
 def poly(a,b):
  v=[1,0,0]
  for t in [1]*a+[e]*b:
   v=[v[0],v[1]+t*v[0],v[2]+t*v[1]]
   if p:v=[u%p for u in v]
  return v
 return [poly(c,d),poly(c-w,d),poly(c,d-w)]
def determinant(M):
 return sum((-1)**sum(i>j for ii,i in enumerate(s) for j in s[ii+1:])*M[0][s[0]]*M[1][s[1]]*M[2][s[2]] for s in itertools.permutations(range(3)))
def rank(M,p):
 if determinant(M)%p:return 3
 if any((M[i][a]*M[j][b]-M[i][b]*M[j][a])%p for i,j in itertools.combinations(range(3),2) for a,b in itertools.combinations(range(3),2)):return 2
 return 1 if any(v%p for col in M for v in col) else 0
def primes(N):
 return [n for n in range(2,N+1) if all(n%d for d in range(2,isqrt(n)+1))]
# independent small rank classification, all r 1..25, odd and characteristic 2.
count=0
for p in primes(43):
 for r in range(1,26):
  w=2*r
  for c,d in ((w,w),(w+1,w+3),(w+4,w+5)):
   for e in range(p):
    M=cols(c,d,w,e,p)
    if p==2:want=2 if r%2 else 1
    elif p%2 and r%p==0:want=1
    elif (2*r+1)%p==0 or e in (0,1):want=2
    else:want=3
    require(rank(M,p)==want,(p,r,c,d,e,rank(M,p),want))
    count+=1
# group parity independently by direct repeated powers, stop upon +/-1.
def odd_order(a,p):
 z=a%p
 while z not in (1,p-1):z=z*a%p
 return z==1
P=[p for p in primes(10000) if p>=5]
safe=[p for p in P if odd_order(2,p) and odd_order(3,p)]
hits=[];checks=0;obs=[]
for k in range(2,21):
 for t in (0,1):
  a,b,c,d=3,4*k-1+2*t,2*k+t,2*k+t
  for p in P:
   e=(-pow(2,a,p)*pow(3,b,p))%p
   M=cols(c,d,2,e,p)
   require(determinant(M)%p==6*e*(1-e)%p, (k,t,p))
   if e==1:
    hits.append((k,t,p))
    # at eps=1 A=[binom(c+d,2), binom(c+d,3), binom(c+d,4)], consistency iff binom(c+d+1,4)==0 mod p
    rhs=[-comb(c+d,j)%p for j in (2,3,4)]
    num=determinant([M[0],M[1],rhs])%p
    require(num==6*comb(c+d+1,4)%p,(k,t,p,num))
    if not num:obs.append((k,t,p))
   checks+=1
result={'rank_checks':count,'primes':len(P),'slope_safe':len(safe),'r1_checks':checks,'slope_hits':len(hits),'distinct_hit_primes':len(set(p for k,t,p in hits)),'slope_hits_consistent_r1':len(obs),'consistent_cases':obs,'p23_both_odd':23 in safe}
print(json.dumps(result,indent=2))
