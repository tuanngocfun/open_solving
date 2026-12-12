"""Finite q=5/7 geometric tightening on the pinned even-index trial."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import sys
front=Path(sys.argv[1])
sch=dict(tuple(map(int,s.split())) for s in (front/'odd-index-two/schedule.tsv').read_text().splitlines())
def factors(e):
    v={}
    for r in range(2,isqrt(e)+1):
        if r*r>e:break
        if e%r:continue
        v[r]=1
        while e%r==0:v[r]*=r;e//=r
    if e>1:v[e]=e
    return v
def order(g,p):
    e=p-1
    for r in factors(e):
        while e%r==0 and pow(g,e//r,p)==1:e//=r
    return e
def prime(p):return p>1 and all(p%i for i in range(2,isqrt(p)+1))
rows=defaultdict(list)
for p in range(5,100002,2):
    if not prime(p):continue
    a,b=(order(g,p) for g in (2,3));e=lcm(a,b);h=(p-1)//e
    if p in (73,97,193,241):print('audit',p,a,b,e,h)
    if e>50000 or h>2 or p in (23,47,71):continue
    v=factors(e);q=max(v)
    if q<5 or q>499:continue
    d={}
    for r in v:
        if r<=53:
            a,b=pow(2,e//r,p),pow(3,e//r,p)
            d[r]=r if a==1 else next(i for i in range(r) if pow(a,i,p)==b)
    extra=h==2 and e%2==0
    if extra: assert e%12==0
    rows[q].append((p,v,d,int(extra)))
print('old/new',*[sum(row[-1]==t for rs in rows.values()for row in rs)for t in (0,1)])
points = defaultdict(int); geo = defaultdict(F)
counts=defaultdict(int); cells=defaultdict(F); parts=defaultdict(F); stage=defaultdict(F); byprime=defaultdict(F);cuts=defaultdict(F)
for q,rs in sorted(rows.items()):
    delta=F(sch[q],100)
    Z=1/(4*delta*(1-delta))
    if q in (11,23):Z*=F(q,q-1)**2
    for (p,v,d,j),(u,w,f,i) in product(rs,repeat=2):
        k=set(v)|set(w);z=Z/(v[q]*w[q])
        for r in k-{q}:
            a,b=v.get(r,1),w.get(r,1)
            den=a*b if r in d and r in f and d[r]!=f[r] else max(a,b)
            z/=den
            if r>=5:
                z*=F(100,100-sch[r])
                if r in (11,23):z*=F(r,r-1)
        t=1 if 5 in k else F(1,4)
        if q==7:z*=1+F(13,36)*t
        if q>7 and 7 in k:z*=1+F(1,6)*t
        counts[q,i+j]+=1; parts[i+j]+=z
        if i+j==0:continue
        dirs={d.get(2),f.get(2)}-{None}; sl={d.get(3),f.get(3)}-{None}
        if len(dirs)==1:
            if 1 not in dirs:cuts["U"]+=z/4;z*=F(3,4)
            elif 2 not in sl and len(sl)<=1:cuts["H"]+=z/6;z*=F(5,6)
        if q in (5,7) and v[q]==w[q]==q and d[q]!=f[q]:
            points[q]+=1
            geo[q]+=z*(F(2,5) if q==5 else F(6,25))
        cells[q,i+j]+=z; stage[q]+=z
        if j:byprime[p]+=z/(i+j)
        if i:byprime[u]+=z/(i+j)
def show(label,x):print(label,'floor (1e15)',int(x*10**15), float(x))
for i,x in parts.items():show('pair'+str(i),x)
for key,x in cuts.items():show(key,x)
assert sum(stage.values())==sum(byprime.values())==parts[1]+parts[2]-sum(cuts.values())
show("increment",sum(stage.values()))
for name,D in [('stage',stage),('prime',byprime)]:
 print(name,[(k,float(x)) for k,x in sorted(D.items(),key=lambda t:-t[1])[:12]])
 print(name,'integer floors 1e15',[(k,int(x*10**15)) for k,x in sorted(D.items(),key=lambda t:-t[1])[:12]])

print('q old new mixed-count new-new-count mixed-postcut-floor new-new-postcut-floor total-postcut-floor (1e15)')
for q,rs in sorted(rows.items()):
 if q>47:break
 n=sum(r[-1] for r in rs)
 print(q,len(rs)-n,n,counts[q,1],counts[q,2],int(cells[q,1]*10**15),int(cells[q,2]*10**15),int(stage[q]*10**15))
print('top added primes p,e,q')
for p,x in sorted(byprime.items(),key=lambda t:-t[1])[:12]:
 print(p,(p-1)//2,max(factors((p-1)//2)))


for q in (5,7):
    show(f"q{q} reduction from nominal geometry",geo[q])
    show(f"q{q} tightened charge",stage[q]-geo[q])
    print("selected",q,points[q])
show("residual finite pair increment",sum(stage.values())-sum(geo.values()))

# Regression gates use integer floors, never float output.
assert counts and points == {5:338,7:1276}
assert tuple(int(geo[q]*10**15) for q in (5,7)) == (3311150498778,3423550304373)
assert int((sum(stage.values())-sum(geo.values()))*10**15) == 56830962478833
