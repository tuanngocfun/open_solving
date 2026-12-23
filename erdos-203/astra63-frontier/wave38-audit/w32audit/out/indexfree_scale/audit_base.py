"""Independent all-divisors and direct modular powers audit."""
from functools import lru_cache
from math import gcd,comb,prod

@lru_cache(None)
def G(e): return gcd(pow(2,e)-1,pow(3,e)-1)

def exact_support(e):
    # All proper divisors, not only e/r, and remove in a different order.
    n=G(e)
    for d in reversed(range(1,e)):
        if e%d==0:
            h=gcd(n,G(d))
            while h!=1:
                n//=h
                h=gcd(n,h)
    return n

def cap(n,b):
    c=0
    while pow(b,c+1)<=n: c+=1
    return c

def audit(q,M,B):
    caps=[0]*(q+1)
    raw=prim=0
    for s in range(1,B+1):
        if s%q==0: continue
        e=q**M*s
        n=exact_support(e)
        raw+=cap(G(e),e+1);prim+=cap(n,e+1)
        # For primitive support, 2^(e/q),3^(e/q) cannot both equal 1.
        a=pow(2,e//q,n); b=pow(3,e//q,n)
        # For normal (1,t), b=a**t in F_p. For vertical normal a=1.
        buckets=[gcd(n,pow(a,t,n)-b) for t in range(q)]+[gcd(n,a-1)]
        rem=n
        for j,z in enumerate(buckets):
            if any(gcd(z,w)>1 for w in buckets[:j]): raise RuntimeError('overlap')
            while gcd(rem,z)>1: rem//=gcd(rem,z)
            caps[j]+=cap(z,e+1)
        if rem!=1: raise RuntimeError('gap')
    N=sum(caps); d=sum(bool(c) for c in caps)
    coeff={0:1}
    for t,c in enumerate(caps[:-1]):
        curr={}
        for i,v in coeff.items():
            for k in range(c+1):
                j=i+k
                curr[j]=(curr.get(j,0)+v*comb(c,k)*pow(t,c-k,q))%q
        coeff=curr
    witnesses=[(i,coeff[i]) for i in range(max(0,N-q+1),q) if coeff.get(i,0)]
    print(f'q={q} M={M} B={B}: raw {raw}, primitive {prim}, N={N}, D={d}, caps {caps}, central witnesses {witnesses}')
    return caps,witnesses
if __name__=='__main__':
    x,w=audit(11,1,88)
    if x!=[2,3,0,0,0,1,3,0,2,3,2,2] or (8,8) not in w: raise RuntimeError("11 mismatch")
    x,w=audit(13,1,116)
    if x!=[3,1,4,2,3,1,2,1,0,3,1,2,1,0] or (12,4) not in w: raise RuntimeError("13 mismatch")
    print('PASS')
