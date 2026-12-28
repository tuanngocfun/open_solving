"""Independent small-cutoff joint-order + peeling replay via direct factor/order computation."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from math import gcd,lcm,isqrt
import subprocess,sys,tempfile
P=5000
qs=(5,7,11,13,17,19)
modes=('W73_EXACT','W73_STRONGER','W74_T2')
def require(c,m):
    if not c: raise RuntimeError(m)
def factors(n):
    ret={}
    d=2
    while d*d<=n:
        while n%d==0:
            ret[d]=ret.get(d,0)+1;n//=d
        d+=1
    if n>1:ret[n]=1
    return ret
def order(a,p):
    x=a%p;k=1
    while x!=1:x=x*a%p;k+=1
    return k
records=[(p,lcm(order(2,p),order(3,p))) for p in range(5,P+1) if all(p%d for d in range(2,isqrt(p)+1))]
def depth(e,q):return 0 if e%q else 1 if e%(q*q) else 2
def slope(p,e,r):
    a=pow(2,e//r,p);b=pow(3,e//r,p)
    if a==1:
        require(b!=1,'total rank zero');return None
    return next(k for k in range(r) if pow(a,k,p)==b)
def selected(d,p,e,q,pool):
    if d<2:return d>0 and pool=='B' or pool=='C'
    # Direct q² linear congruence, independent of projected mod-q predicate.
    a=pow(2,e//(q*q),p);b=pow(3,e//(q*q),p)
    if pow(a,q,p)==1:return False
    return next(k for k in range(q*q) if pow(a,k,p)==b)%q in (0,1)
def peel(q,pool,mode):
    rows={p:e for p,e in records if selected(depth(e,q),p,e,q,pool)}
    original=len(rows);g=sum(depth(e,q)==2 for e in rows.values())
    while rows:
        groups=defaultdict(lambda:defaultdict(list))
        for p,e in rows.items():
            for r,s in factors(e).items():groups[r][s].append((p,e))
        eliminate=set()
        for r,d in groups.items():
            H=d[max(d)];n=len(H)
            directions=Counter(slope(p,e,r) for p,e in H)
            t1,t2=(sorted(directions.values(),reverse=True)+[0,0])[:2]
            rm=n<r or (mode==0 and n==r and t1<r) or (mode>=1 and t1<r and n<r+t1) or (mode==2 and t1<r and n==r+t1 and t2>=2 and t1*(t1-1)+t2<r)
            if rm:eliminate.update(p for p,_ in H)
        if not eliminate:break
        rows={p:e for p,e in rows.items() if p not in eliminate}
    counts=[sum(depth(e,q)==d for e in rows.values()) for d in range(3)]
    charges=[sum((Fraction((1,q,q*q)[d],e) for e in rows.values() if depth(e,q)==d),Fraction()) for d in range(3)]
    return original,g,len(rows),*counts,*(x.numerator*10**9//x.denominator for x in charges)
src=Path(sys.argv[1]).read_text()
require(src.count('P = 50000000;')==1,'source mismatch')
src=src.replace('P = 50000000;',f'P = {P};')
# At toy integer boundaries the original deliberately fails closed; expose bracket instead.
old='if (l != h) throw std::runtime_error("indeterminate floor");'
require(src.count(old)==1,"floor-check marker")
src=src.replace(old,"")
old2='std::cout << " ch" << d << "=" << (U)l;'
require(src.count(old2)==1,"floor-output marker")
src=src.replace(old2,'std::cout << " ch" << d << "=" << (U)l << ":" << (U)h;')
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/'toy.cpp';b=Path(t)/'toy';p.write_text(src)
    subprocess.run(['g++','-O3','-std=c++17',str(p),'-o',str(b)],check=True)
    out=subprocess.check_output([str(b)],text=True)
require(out.splitlines()[0]==f'CENSUS {len(records)}','census prime count')
keys=set()
for l in out.splitlines()[1:]:
    v=dict(tok.split('=') for tok in l.split()[1:])
    q,pool,mode=int(v['q']),v['pool'],modes.index(v['mode'])
    require((q,pool,mode) not in keys,'duplicate');keys.add((q,pool,mode))
    exp=peel(q,pool,mode)
    got=tuple(int(v[k]) for k in ('init','ng','surv','d0','d1','d2'))
    require(got==exp[:6],f'{q},{pool},{mode} {got} != {exp[:6]}')
    for d in range(3):
        lo,hi=map(int,v[f'ch{d}'].split(':'))
        require(lo<=exp[6+d]<=hi and hi-lo<=1,'bracket mismatch')
require(keys==set(product(qs,'ABC',range(3))),'missing keys')
print(f'PASS {len(records)} direct joint-order values, all 54 output rows count and bounds against exact Fraction floors at cutoff {P}')
# Escape-set counterexample, smaller than W74 claimed bound.
for q in qs:
    pts={(x,m*x%q) for x in range(1,q) for m in range(1,q)}
    require(pts==set(product(range(1,q),repeat=2)),'escape counterexample')
print('PASS six escape counterexamples: q−1 distinct lines through origin, t1=1, cover (F_q*)², violating n<(q−1)+t1')
