"""Exact enumeration of outside-base p with joint order <=300."""
import json
from math import gcd, lcm, isqrt

def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        yield n

def order(a,p):
    x=1
    for e in range(1,p):
        x=x*a%p
        if x == 1:
            return e
    raise ValueError("order not found")

cap=300
support=set()
for e in range(1,cap+1):
    g=gcd((1<<e)-1,3**e-1)
    for p in factors(g):
        support.add(p)
rows=[]
for p in sorted(support):
    if p<5 or any(p%d==0 for d in range(2,isqrt(p)+1)):
        raise ValueError("not a qualifying prime")
    e=lcm(order(2,p),order(3,p))
    if e>cap:
        raise ValueError("order outside cap")
    rows.append((p,e))

result=[]
for L,q,K in [(10004400,1000,46),(10208880,1000,74),(10462320,500,62),(10462320,1000,74)]:
    ext=[(p,e) for p,e in rows if p>q and L%e!=0]
    result.append({"L":L,"q_min_strict":q,"K_threshold":K,"K_order_capped":len(ext),"external":ext,"budget_met":len(ext)<=K})
print(json.dumps({"order_cap":cap,"global_count":len(rows),"cases":result},indent=2))
