#!/usr/bin/env python3
"""Independent integer replay of the MOD36 hybrid cardinality extension.

The original <=35000 census and structural lemmas are pinned. This replay
independently constructs orders 35001..40000 by primitive gcd stripping,
rebuilds the original odd deletion schedule and scans all 12+4 offset orbits.
Run with Python 3.10+, NumPy, and access to the pinned repository; alternatively,
put both named pinned inputs in the working directory for an offline run.
Do not pass -O: the checks are intentionally fail-closed.
"""
import sys
from math import gcd
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import product

import urllib.request, json, time
from hashlib import sha256
from pathlib import Path
if not __debug__: raise RuntimeError('Do not pass -O to the verifier')
URL='https://raw.githubusercontent.com/tuanngocfun/open_solving/3696c5e1078f78bc57ed55fb153dae42257d4e50/erdos-203/combined-screen/data/'
DIGEST={
    'order35000_pool.txt':'ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e',
    'smooth53_mod36.json':'25f2a836e002365121146ba2ebfc7fa738afd14e1e5384784345f53fd2d62824',
}
def get(name):
    p=Path(name)
    if p.exists():
        data=p.read_bytes()
    else:
        for i in range(4):
            try:
                with urllib.request.urlopen(URL+name, timeout=25) as response:
                    data=response.read()
                break
            except Exception:
                if i==3:raise
                time.sleep(1)
    assert sha256(data).hexdigest()==DIGEST[name], f'wrong pinned input: {name}'
    return data
rows=dict(map(lambda l:map(int,l.split()),get('order35000_pool.txt').splitlines()))
weights=json.loads(get('smooth53_mod36.json'))['weights']
print('downloaded',len(rows),len(weights),flush=True)


assert len(rows)==5713
@lru_cache(None)
def fac(e):
    v={}
    q=2
    while q*q<=e:
        while e%q==0:
            v[q]=v.get(q,0)+1
            e//=q
        q+=1
    if e>1:v[e]=1
    return v
@lru_cache(None)
def norm(p,e,q):
    a,b=(pow(x,e//q,p) for x in (2,3))
    if a==1:return q
    for d in range(q):
        if pow(a,d,p)==b:return d
    raise AssertionError()
A={5,7,13,19}
groups=defaultdict(list)
for p,e in sorted(rows.items(),key=lambda kv:(kv[1],kv[0])):
    if p not in A:
        for q,a in fac(e).items():
            if q>=5 and a==1:groups[q].append(p)
used=set(A)
anchors={}
for q in sorted(groups,reverse=True):
    dirs=set()
    for p in groups[q]:
        if p in used:continue
        a=norm(p,rows[p],q)
        if a in dirs:continue
        anchors.setdefault(q,[]).append(p)
        dirs.add(a);used.add(p)
        if len(dirs)==(max(1,q*24//100) if q<=100 else 10):break
assert (len(anchors),sum(map(len,anchors.values())))==(1068,3006)
assert all(all(fac(rows[p]).get(q)==1 for p in ps)
           and any((p-1)%(q*q)!=0 for p in ps) for q,ps in anchors.items())
fl={q:F(q,q-len(ps)+1 if len(ps)>1 else q-1) for q,ps in anchors.items()}
for q in range(5,35001,2):
    if q not in fl and fac(q)=={q:1}:fl[q]=F(q*q,q*q-1)
s=sorted((q,k) for q,k in fl.items() if q<=100)
c=max(k for q,k in fl.items() if q>100)
assert c<101 and all(2*k<q for q,k in s)
def tail(g,cap):
    # Since d divides e, e >= the first d-multiple >= cap.
    # All n additional large q are at least 101. After the first crossing,
    # adding q multiplies each term by c_q/q<1, so prune its descendants.
    # The original (35001)/35000 product allows all q above the cap table;
    # it does not change when the order cutoff moves to 40000.
    def visit(i,d,w):
        z=max(w*c**n/max(d*((cap+d-1)//d),d*101**n) for n in range(4))
        return z if d>=cap else max([z]+[visit(j+1,d*q,w*k) for j,(q,k) in enumerate(s[i:],i)])
    return visit(0,g,F(1))*F(35001,35000)

import numpy as np
D=10**9
SCALE=10**9
EOLD=35000
EEXT=40000
anchors2={5:(4,1,3),7:(6,2,1),13:(12,1,4),19:(18,1,13)}
G=(1,2,3,4,6,9,12,18,36)
pts=list(product(range(36),repeat=2))
def hit(t,x,y):return (t[1]*x+t[2]*y)%t[0]
def shifts(x,y):return tuple(hit(t,x,y) for t in anchors2.values())
shifts_all=[shifts(x,y) for x,y in pts]
def reps(cube):
    if not cube:
        H={s[2:] for s in shifts_all if s[:2]==(0,0)}
        todo=set(product(range(12),range(18)))
        while todo:
            a,b=min(todo)
            todo-={( (a+c)%12, (b+d)%18) for c,d in H}
            yield (0,0,a,b)
    else:
        assert all(rows[p]==t[0] for p,t in anchors2.items())
        H={shifts(x,y) for x,y in pts if x%3==y%3==0}
        todo=set(product(range(4),range(0,6,3),range(0,12,3),range(0,18,3)))
        while todo:
            rep=min(todo)
            todo-={tuple((a+b)%t[0] for a,b,t in zip(rep,h,anchors2.values())) for h in H}
            yield rep
def cube_lift(pure,rep):
    for (x,y),s in zip(pts,shifts_all):
        src=tuple((r-h)%t[0] for r,h,t in zip(rep,s,anchors2.values()))
        if src in pure:break
    z=pure[src]
    w=[0 if x1%3==y1%3==0 else z[((x1-x)%36)*36+(y1-y)%36] for x1,y1 in pts]
    z=sum(w)
    out=[a*D//z for a in w]
    out[next(i for i,a in enumerate(w) if a)]+=D-sum(out)
    return out
def directions(m,p):
    if m==1:return [(0,0)]
    return [(1,a) for a in range(m)]+[(a,1) for a in range(0,m,p)]
def crt(a,b,m,n):return a if n==1 else a+m*((b-a)*pow(m,-1,n)%n)
def primitive_type(d):
    m,n=gcd(d,4),gcd(d,9)
    return [(d,crt(a,c,m,n),crt(b,f,m,n)) for (a,b),(c,f) in product(directions(m,2),directions(n,3))]
@lru_cache(None)
def labels(t):
    return np.array([hit(t,x,y) for x,y in pts],dtype=np.int64)
def profile(p,e):
    m,n=gcd(e,4),gcd(e,9)
    def f(r,M):
        if M==1:return 0,0
        x,y=(pow(z,e//M,p) for z in (2,3))
        if pow(x,M//r,p)!=1:
            return 1,next(j for j in range(M) if pow(x,j,p)==y)
        return next(j for j in range(M) if pow(y,j,p)==x),1
    a,b=f(2,m);c1,d=f(3,n)
    return (m*n,crt(a,c1,m,n),crt(b,d,m,n))
@lru_cache(None)
def gc(e):return gcd((1<<e)-1,pow(3,e)-1)
def more(t):
    for e in range(EOLD+1,t+1):
        r=gc(e)
        for q in fac(e):
            while (z:=gcd(r,gc(e//q)))>1:r//=z
        step=e*(1+e%2); p=step+1
        while p*p<=r:
            if r%p==0:
                yield p,e
                while r%p==0:r//=p
            p+=step
        if r>1:
            assert (r-1)%step==0
            yield r,e
known_extra=dict(more(EEXT))
assert len(known_extra)==730 and not set(known_extra).intersection(rows)
new_data=''.join(f'{p} {e}\n' for p,e in sorted(known_extra.items())).encode()
assert sha256(new_data).hexdigest()=='a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55'
for p,e in known_extra.items():
    assert pow(2,e,p)==pow(3,e,p)==1
    assert all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in fac(e))
print('new distinct primes with 35001 <= e <= 40000:',len(known_extra),flush=True)
def ceil_weight(u):return -(-u.numerator*SCALE//u.denominator)
def verify_worst(U,N):
    ans=-1
    pair=None
    # Bound the int64 arithmetic explicitly; final terms are nonnegative.
    assert all(int(u[N]) >= 0 for u in U)
    assert SCALE*(SCALE+int(U[2][N])) < 2**63
    B=np.minimum(U[1][:N+1],SCALE)
    for i in range(N+1):
        a=min(int(U[0][i]),SCALE)
        vals=a*SCALE+B[:N-i+1]*(SCALE-a)+SCALE*U[2][N-i::-1]
        jm=int(vals.argmax())
        check=int(vals[jm])
        if check>ans:
            ans=check
            pair=(i,jm,N-i-jm)
    return ans,pair
prep=[]
for p,e in {**rows,**known_extra}.items():
    if p in used:continue
    grp=0 if set(fac(e))<={2,3} else 1 if gcd(e,6)==1 else 2
    t=profile(p,e); c=F(t[0],e)
    for q in fac(e):
        if q<5:continue
        if q>35000: c*=F(q*q,q*q-1)
        elif q not in anchors or len(anchors[q])>1 or norm(p,e,q)==norm(anchors[q][0],rows[anchors[q][0]],q):c*=fl[q]
    prep.append((p,e,grp,t,c,e%3==0 and ((p-1)//e)%3!=0))
pure=dict(zip(reps(False),weights))
assert len(pure)==12
cases=[(False,rep,w) for rep,w in pure.items()]+[(True,rep,cube_lift(pure,rep)) for rep in reps(True)]
assert len(cases)==16
gforms={g:primitive_type(g) for g in G}

E=EEXT
BUDGET={False:1345,True:1714}
tf={g:tail(g,E+1) for g in G}
results={False:[],True:[]}
fails={False:[],True:[]}
for cube,rep,w in cases:
    assert sum(w)==D and all(wi>=0 and all(hit(t,x,y)!=a for t,a in zip(anchors2.values(),rep)) and (not cube or x%3 or y%3) for (x,y),wi in zip(pts,w) if wi>0)
    w=np.array(w,dtype=np.int64)
    @lru_cache(None)
    def mass(t,zero3=False):
        sums=np.zeros(t[0],dtype=np.int64)
        np.add.at(sums,labels(t),w)
        return F(int((sums[::3] if zero3 else sums).max()),D)
    far={g:max(g*mass(t) for t in gforms[g])*tf[g] for g in G}
    mixed=max(far.values())
    N=BUDGET[cube]
    W=[[ceil_weight(z)]*(N+1) for z in [mixed,far[1],mixed]]
    for p,e,grp,t,c,saturated in prep:
        if e<=E:W[grp].append(ceil_weight(c*mass(t,cube and saturated)))
    U=[]
    for z in W:
        z=sorted(z,reverse=True)[:N+1]
        assert sum(z)<2**63
        U.append(np.array([0]+z,dtype=np.int64).cumsum())
    cap,sp=verify_worst(U,N)
    fail,fp=verify_worst(U,N+1)
    results[cube].append((cap,rep,sp))
    fails[cube].append((fail,rep,fp))
    print('cube' if cube else 'noncube',rep,N,cap,sp,flush=True)
for cube in (False,True):
    cap,rep,sp=max(results[cube])
    fail=max(fails[cube])[0]
    n=BUDGET[cube]
    assert cap<SCALE**2
    assert (cap,fail)==({False:(999943867909875088,1000061533909875088),True:(999891221521822096,1000012205521822096)}[cube])
    print('MAX', 'cube' if cube else 'noncube', n, F(cap,SCALE**2),rep,sp,'next budget majorant',F(fail,SCALE**2),flush=True)
