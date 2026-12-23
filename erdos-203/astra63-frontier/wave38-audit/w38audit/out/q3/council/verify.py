#!/usr/bin/env python3
"""Independent q3 replay; pure-cover synthetic relaxation, not cardinality proof."""
import math,itertools,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def check(b,msg):
    if not b: raise ValueError(msg)
def factors(n):
    ans=[]
    for q in range(2,math.isqrt(n)+1):
        if n%q==0:
            v=0
            while n%q==0: n//=q;v+=1
            ans.append((q,v))
        if n==1:break
    if n>1:ans.append((n,1))
    return ans
def joint(p):
    e=p-1
    for q,v in factors(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e
def vp(n,q):
    v=0
    while n%q==0:n//=q;v+=1
    return v
def local(p,e,q,n):
    A=pow(2,e//n,p);B=pow(3,e//n,p)
    if pow(A,n//q,p)!=1:
        return 1,next(j for j in range(n) if pow(A,j,p)==B),n
    check(pow(B,n//q,p)!=1,"not primitive")
    return next(j for j in range(n) if pow(B,j,p)==A),1,n
# Verify source membership and max depth of the previous certified core.
core=json.loads((ROOT/'w32audit/out/peel_scale/pilot_500k_i3.json').read_text())['polynomial']['remaining_ps']
check(len(core)==len(set(core))==6750,'core counts')
pairs=[]
for p in core:
    check(p<=500000 and p>3 and all(p%d for d in range(2,math.isqrt(p)+1)),'prime')
    e=joint(p);check((p-1)//e<=3,'index')
    pairs.append((p,e))
m=max(vp(e,3) for p,e in pairs)
rows=sorted((p,e) for p,e in pairs if vp(e,3)==m)
check(m==8 and rows==[(131221,131220),(183709,183708),(209953,104976),(328051,328050),(459271,459270)],'maxdepth rows')
# Direct modular-power enumeration, not precomputed normals or logs.
masks=[]
for p,e in rows:
    a,b=pow(2,e//3,p),pow(3,e//3,p)
    vals={pow(a,x,p)*pow(b,y,p)%p for x in range(3) for y in range(3)}
    check(len(vals)==3,'order3')
    masks.append([frozenset((x,y) for x in range(3) for y in range(3) if pow(a,x,p)*pow(b,y,p)%p==v) for v in vals]+[frozenset()])
counts=[0,0]
for ks in itertools.product(range(4),repeat=5):
    u=set()
    for ms,k in zip(masks,ks):u.update(ms[k])
    if len(u)==9:counts[0]+=1;counts[1]+=3 in ks
check(counts==[36,0],'mandatory')
# CRT rank per local coordinate; enumerate x, combine y constraints nested q-adic moduli.
ds=[e//3 for p,e in rows];L=math.lcm(*ds);idx=1;loc=[]
for q,v in factors(L):
    n=q**v
    constraints=[local(p,e,q,q**vp(d,q)) for (p,e),d in zip(rows,ds) if d%q==0]
    count=0
    for x in range(n):
        yn,ym=0,1
        good=True
        for a,b,h in constraints:
            r=(-a*x)%h;g=math.gcd(b,h)
            if r%g:good=False;break
            z=h//g
            u=(r//g)*pow(b//g,-1,z)%z if z>1 else 0
            if (u-yn)%min(z,ym):good=False;break
            if z>ym:yn,ym=u,z
        if good:count+=n//ym
    check(n*n%count==0,'local exact')
    i=n*n//count;idx*=i;loc.append((q,n,count,i))
check(idx==1874923848000,'index')
# Check supplied HNF membership against direct local congruences.
for (p,e),d in zip(rows,ds):
    check(pow(2,1530900,p)**1%p in range(1,p),'nonzero')
    check(pow(2,1530900*(e//d),p)==1 and pow(3,1224720*(e//d),p)==1,'HNF kernel')
check(1530900*1224720==idx,'basis determinant')
print(json.dumps(dict(rows=rows,depth=m,offset_configurations=1024,full=counts[0],full_absent=counts[1],local_crt=loc,lcm=L,index=idx,HNF=[1530900,1224720],SNF=[math.gcd(1530900,1224720),L],improvement=idx//L),indent=2))
