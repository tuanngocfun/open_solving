"""Direct grid-count oracle for the exact stripe density law in W96."""
import math
from fractions import Fraction

def chk(x,why):
    if not x: raise RuntimeError(why)

def divisors(n):return [d for d in range(1,n+1) if n%d==0]
def prime(n):return n>=2 and all(n%x for x in range(2,math.isqrt(n)+1))
n=aligned=uniform=0
for L in range(2,49):
    ds=divisors(L)
    for p in range(5,151):
        if not prime(p) or pow(2,L,p)!=1 or pow(3,L,p)!=1:continue
        d=next(t for t in ds if pow(2,t,p)==pow(3,t,p)==1)
        pts=[(a,b) for a in range(L) for b in range(L) if pow(2,a,p)*pow(3,b,p)%p==1]
        chk(len(pts)*d==L*L,('density',L,p,d))
        for q in (q for q in ds if prime(q)):
            for u,v in [(1,v) for v in range(q)]+[(0,1)]:
                is_aligned=d%q==0 and pow(pow(2,d//q,p),(-v)%q,p)*pow(pow(3,d//q,p),u%q,p)%p==1
                counts=[0]*q
                for a,b in pts:counts[(u*a+v*b)%q]+=1
                want=[len(pts)]+[0]*(q-1) if is_aligned else [len(pts)//q]*q
                chk(want==counts,('stripe',L,p,d,q,u,v,counts,want))
                for k in range(1,q):
                    den=(L*L//q)*(q-k)
                    chk(Fraction(sum(sorted(counts,reverse=True)[:q-k]),den)==(Fraction(q,(q-k)*d) if is_aligned else Fraction(1,d)),('conditioned',L,p,d,q,k))
                    n+=1;aligned+=is_aligned;uniform+=not is_aligned
print('stripe-law cases',n,'aligned',aligned,'uniform',uniform)
