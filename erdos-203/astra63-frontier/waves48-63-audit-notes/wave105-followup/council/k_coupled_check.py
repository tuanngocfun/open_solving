#!/usr/bin/env python3
"""Independent census and endpoint checker using direct powers and full fibre bitmasks."""
from pathlib import Path
from collections import defaultdict
from itertools import product
from math import gcd, lcm, isqrt, prod
import json

ROOT=Path(__file__).resolve().parent.parent
ledger=json.loads((ROOT/'k_order/exact_joint_order.json').read_text())
rows=ledger['gcd_records']; cap=1100
if len(rows)!=cap:raise ValueError("incomplete period rows")
support=set()
for e,r in enumerate(rows,1):
    g=gcd((1<<e)-1,3**e-1)
    f=r['factors']
    if r['e']!=e or prod(p**v for p,v in f)!=g or r['gcd']!=str(g) or len(f)!=len({p for p,v in f}) or any(type(p) is not int or type(v) is not int or v<1 or p<5 for p,v in f):raise ValueError("gcd factor product")
    support.update(p for p,v in f)
for p in support:
    if any(p%d==0 for d in range(2,isqrt(p)+1)):raise ValueError("nonprime")
# compute exact order using first common return, never use supplied e.
orders={}
for p in support:
    a=b=1
    for e in range(1,p):
        a=a*2%p;b=b*3%p
        if a==b==1:
            orders[p]=e;break
    else:raise ValueError("order absent")
if sorted(orders.items())!=sorted(map(tuple,ledger['support'])):raise ValueError("ledger order mismatch")

bases={}
for line in (ROOT/'coupled_order/basepool_prior.txt').read_text().splitlines():
    L,n,*pp=map(int,line.split()); s=set(pp)
    if n!=len(pp) or len(s)!=n:raise ValueError("bad base")
    if any((L%e==0)!=(p in s) for p,e in orders.items()):raise ValueError("base/external inconsistency")
    if any(pow(2,L,p)!=1 or pow(3,L,p)!=1 for p in s):raise ValueError("base membership")
    bases[L]=s
cases=((10004400,1000,46),(10208880,1000,74),(10462320,500,62),(10462320,1000,74))
bounds=[]
for L,q,K in cases:
    count=lambda M:sum(p>q and e<=M and p not in bases[L] for p,e in orders.items())
    safe=max(M for M in range(cap+1) if count(M)<=K); nxt=safe+1
    bounds.append(dict(L=L,qmin=q,K=K,last_safe_M=safe,last_safe_count=count(safe),crossing_M=nxt,crossing_count=count(nxt)))
if [r['last_safe_M'] for r in bounds]!=[802,1030,647,1030]:raise ValueError("crossing errors")
# all six coupled endpoints; compute all residues independently via integer powers -> bitsets.
endpoints=[(10004400,1000,934),(10004400,1000,935),(10208880,1000,1100),(10462320,500,695),(10462320,500,696),(10462320,1000,1100)]
pools=[bases[L]|{p for p,e in orders.items() if p>q and e<=M and p not in bases[L]} for L,q,M in endpoints]
allp=set.union(*pools); cp=[5,7,11,13]; leaves=allp-set(cp)
pts=[2**a*3**b for a in range(40) for b in range(50)]
full=(1<<len(pts))-1
fis={}
allmasks={}
for p in allp:
    r=defaultdict(int)
    for i,x in enumerate(pts):r[x%p]|=1<<i
    allmasks[p]=[r.get(i,0) for i in range(p)] if p in cp else []
    fis[p]=sorted([(v.bit_count(),v) for v in r.values()],reverse=True)
membership={p:[j for j,P in enumerate(pools) if p in P] for p in leaves}
best=[0]*len(pools); nstates=0
for r0,r1,r2,r3 in product(*(allmasks[p] for p in cp)):
    U=r0|r1|r2|r3; R=full^U
    value=[U.bit_count()]*len(pools)
    for p in leaves:
        w=0
        for c,f in fis[p]:
            if c<=w:break
            w=max(w,(R&f).bit_count())
        for j in membership[p]:value[j]+=w
    best=list(map(max,best,value));nstates+=1
if nstates!=5005 or best!=[1998,2001,1990,1998,2002,1987]:raise ValueError("fan extrema mismatch")
print(json.dumps(dict(status='PASS',gcds=cap,primes=len(support),center_states=nstates,cardinality=bounds,coupled=[dict(L=L,qmin=q,M=M,B=v)for (L,q,M),v in zip(endpoints,best)]),indent=2))
