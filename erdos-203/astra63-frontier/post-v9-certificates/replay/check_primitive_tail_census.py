"""Complete independent joint-order census off the mod-36 table, no solver."""
from functools import lru_cache
from hashlib import sha256
from math import gcd

def factors(n):
    out=[]
    q=2
    while q*q<=n:
        if n%q==0:
            out.append(q)
            while n%q==0:n//=q
        q+=1
    return out+[n] if n>1 else out

@lru_cache(None)
def G(e):
    return gcd((1<<e)-1,3**e-1)

rows={}
for e in range(35001,40001):
    r=G(e)
    P=factors(e)
    for q in P:
        while (g:=gcd(r,G(e//q)))>1:
            r//=g
    # Every remaining prime has joint order exactly e, so is 1 mod e
    # and is odd. When e is odd this implies 1 mod 2e.
    step=e*(1+e%2)
    p=step+1
    def add(p):
        assert p not in rows and (p-1)%step==0
        assert pow(2,e,p)==pow(3,e,p)==1
        assert all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in P)
        rows[p]=e
    while p*p<=r:
        if r%p==0:
            add(p)
            while r%p==0:r//=p
        p+=step
    if r>1:add(r)
for cap,n,digest in [
    (39000,582,'ff58b6b728f9b9a98e84594ccbb522cbd9201bb3b3b3eba2acc544e837dadfc1'),
    (40000,730,'a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55'),
]:
    order=[(p,e) for p,e in sorted(rows.items()) if e<=cap]
    h=sha256(''.join(f'{p} {e}\n' for p,e in order).encode()).hexdigest()
    assert (len(order),h)==(n,digest)
    print(35001,cap,n,h)
