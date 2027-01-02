"""Independent all-prime e<=300 census and transition audit; stdlib only."""
import math,itertools,json
from fractions import Fraction

def factor(n):
 r=[]; p=2
 while p*p<=n:
  if n%p==0:
   r.append(p)
   while n%p==0:n//=p
  p += 1
 if n>1:r.append(n)
 return r

def order(a,p):
 x=1
 for k in range(1,p):
  x=x*a%p
  if x==1:return k
 raise ValueError('no order')
pool=set()
for k in range(1,301):pool.update(factor(math.gcd(2**k-1,3**k-1)))
rows=sorted((p,order(2,p),order(3,p)) for p in pool); rows=[(*r,math.lcm(r[1],r[2])) for r in rows]
def max_fan(W,M):
 n=2000; full=(1<<n)-1; centers=[]; tail=[]
 for p,a,b,e in rows:
  if e>M:continue
  fibres={}
  for i in range(n):
   res=pow(2,i//W,p)*pow(3,i%W,p)%p
   fibres[res]=fibres.get(res,0)|(1<<i)
  ms=tuple(fibres.values())
  if p in (5,7,11,13): centers.append(ms+(0,))
  else: tail.append(ms)
 best=-1; count=0
 for u in itertools.product(*centers):
  union=0
  for z in u:union|=z
  residual=full^union
  bound=union.bit_count()+sum(max((m&residual).bit_count() for m in ms) for ms in tail)
  best=max(best,bound);count+=1
 return {'columns':W,'M':M,'B':best,'states':count}
print(json.dumps({'primes':len(rows),'largest_prime':max(r[0] for r in rows),'rows':rows,'sum_inv_e':str(sum((Fraction(1,r[3]) for r in rows),Fraction())), 'transition':[max_fan(w,m) for w in (45,50) for m in (119,120)]},indent=2))
