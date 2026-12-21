"""Finite joint-order census, odd-deletion schedule and mod-144 cell types."""
from math import gcd
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import product

from hashlib import sha256
from pathlib import Path
if not __debug__: raise RuntimeError('Do not pass -O to the verifier')
DATA=Path(__file__).resolve().parents[1]/'mod36'
def get_rows():
    raw=(DATA/'order35000_pool.txt').read_bytes()
    assert sha256(raw).hexdigest()=='ce8a60108021e25ecae8a43ca11ac14851ee047398803b5147898d3ad7d96f5e'
    return dict(tuple(map(int,l.split())) for l in raw.splitlines())
rows=get_rows()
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
EOLD=35000
EEXT=40000
anchors2={5:(4,1,3),7:(6,2,1),13:(12,1,4),19:(18,1,13)}
def hit(t,x,y):return (t[1]*x+t[2]*y)%t[0]
def directions(m,p):
    if m==1:return [(0,0)]
    return [(1,a) for a in range(m)]+[(a,1) for a in range(0,m,p)]
def crt(a,b,m,n):return a if n==1 else a+m*((b-a)*pow(m,-1,n)%n)
def primitive_type(d):
    m,n=gcd(d,16),gcd(d,9)
    return [(d,crt(a,c,m,n),crt(b,f,m,n)) for (a,b),(c,f) in product(directions(m,2),directions(n,3))]
def profile(p,e):
    m,n=gcd(e,16),gcd(e,9)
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
M=144
K=tuple((12*i%M,24*i%M) for i in range(12))
TORUS=list(product(range(M),repeat=2))
Q=sorted({min(((x+a)%M,(y+b)%M) for a,b in K) for x,y in TORUS})
assert len(Q)==1728
base={**anchors2,17:(16,14,1)}
anchor_order=tuple(base)
assert anchor_order==(5,7,13,19,17)
assert all(rows[p]==t[0]==p-1 for p,t in base.items())
assert 17 not in used
for p,t in base.items():
    g,a,b=t
    assert any(profile(p,g)==(g,a*u%g,b*u%g) for u in range(g) if gcd(u,g)==1)

def offset(x,y):
    return tuple(hit(t,x,y) for t in base.values())
def orbit_reps(cube):
    H={offset(x,y) for x,y in TORUS if not cube or (x%3==y%3==0)}
    allowed=set(product(*(range(0,t[0],3 if cube and t[0]%3==0 else 1) for t in base.values())))
    # The indicated representatives are independently checked by exhaustion.
    out=list(product((0,), (0,3),range(0,12,3 if cube else 1),(0,9),(0,)))
    orders=tuple(t[0] for t in base.values())
    assert len(allowed)==len(out)*len(H)
    for rep in out:
        for v in H:
            allowed.remove(tuple((a+b)%m for a,b,m in zip(rep,v,orders)))
    assert not allowed
    return out
def safe_cells(cube,rep):
    return [(k,l) for k,l in Q if (not cube or k%3 or l%3) and all(a!=b for a,b in zip(offset(k,l),rep))]
def reduce_form(t):
    g,a,b=t
    h=gcd(g,12*(a+2*b))
    if h==1:return (1,0,0)
    return (h,a%h,b%h)
def admissible(t,cube,locked):
    return range(0,t[0],3 if cube and locked and t[0]%3==0 else 1)
def row_group(e):
    return 0 if set(fac(e))<={2,3} else 1 if gcd(e,6)==1 else 2
@lru_cache(None)
def finite_profiles(extra=()):
    data=[]
    for p,e in {**rows,**known_extra,**dict(extra)}.items():
        if p in used or p==17:continue
        t=reduce_form(profile(p,e))
        c=F(t[0],e)
        for q in fac(e):
            if q<5:continue
            if q>35000:c*=F(q*q,q*q-1)
            elif q not in anchors or len(anchors[q])>1 or norm(p,e,q)==norm(anchors[q][0],rows[anchors[q][0]],q):c*=fl[q]
        data.append((p, e, row_group(e),t,c,e%3==0 and ((p-1)//e)%3!=0))
    return data
def tails_for(coeffs):
    # coeffs[(group,g)] already bounds odd inflation divided by e.
    data=[]
    for (grp,g),c in sorted(coeffs.items()):
        for h,a,b in set(map(reduce_form,primitive_type(g))):
            data.append((grp,(h,a,b),h*c))
    return data
