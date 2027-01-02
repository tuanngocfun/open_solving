"""Independent census implementation at small cutoffs, without SPF or BSGS.

Joint exponents use separate order-by-repeated-multiplication then lcm.
Selection projects directly from the cyclic order-q² group.
Compare every scalar count and exact rational charge floors, allowing the
C++ diagnostic bracket only in the explicitly altered toy copy.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from math import lcm,isqrt
import subprocess,sys,tempfile

QS=(5,7,11,13,17,19)
MODES=('W73_EXACT','W73_STRONGER','W74_T2')
NAMES=('init','ng','rounds','grp_c1','grp_c2','grp_c3','surv','d0','d1','d2')
KEYS={(q,p,m) for q in QS for p in ('A','B','C','ALL_D2') for m in range(3) if p!='ALL_D2' or m!=0}
def require(c,m):
    if not c: raise RuntimeError(m)
def factors(n):
    ret={}
    for d in range(2,isqrt(n)+1):
        if d*d>n:break
        while n%d==0:ret[d]=ret.get(d,0)+1;n//=d
    if n>1:ret[n]=1
    return ret
def order(a,p):
    x=a%p;k=1
    while x!=1:x=x*a%p;k+=1
    return k
def slope(p,e,r):
    a=pow(2,e//r,p);b=pow(3,e//r,p)
    if a==1:
        require(b!=1,'nonprimitive');return None
    return next(k for k in range(r) if pow(a,k,p)==b)
def depth(e,q):return 0 if e%q else 1 if e%(q*q) else 2
def selected(d,p,e,q,pool):
    if pool=='ALL_D2': return d==2
    if d<2:return (d==1 and pool=='B') or pool=='C'
    a=pow(2,e//(q*q),p);b=pow(3,e//(q*q),p)
    if pow(a,q,p)==1:return False
    return next(k for k in range(q*q) if pow(a,k,p)==b)%q in (0,1)
def peel(q,pool,mode,records):
    rows={p:e for p,e in records if selected(depth(e,q),p,e,q,pool)}
    original=len(rows)
    g=sum(depth(e,q)==2 for e in rows.values())
    rounds=0;cs=Counter()
    while rows:
        groups=defaultdict(lambda:defaultdict(list))
        for p,e in rows.items():
            for r,s in factors(e).items():groups[r][s].append((p,e))
        eliminate=set()
        for r,d in groups.items():
            H=d[max(d)];n=len(H)
            directions=Counter(slope(p,e,r) for p,e in H)
            t1,t2=(sorted(directions.values(),reverse=True)+[0,0])[:2]
            reason=1 if n<r else 2 if ((mode==0 and n==r and t1<r) or (mode>=1 and t1<r and n<r+t1)) else 3 if (mode==2 and t1<r and n==r+t1 and t2>=2 and t1*(t1-1)+t2<r) else 0
            if reason:
                eliminate.update(p for p,_ in H)
                cs[reason]+=1
        if not eliminate:break
        rows={p:e for p,e in rows.items() if p not in eliminate}
        rounds+=1
    counts=[sum(depth(e,q)==d for e in rows.values()) for d in range(3)]
    charges=[sum((Fraction((1,q,q*q)[d],e) for e in rows.values() if depth(e,q)==d),Fraction()) for d in range(3)]
    return original,g,rounds,cs[1],cs[2],cs[3],len(rows),*counts,*(x.numerator*10**9//x.denominator for x in charges)
def test(src,P):
    records=[(p,lcm(order(2,p),order(3,p))) for p in range(5,P+1) if all(p%d for d in range(2,isqrt(p)+1))]
    old='if (l != h) throw std::runtime_error("indeterminate floor");'
    require(src.count(old)==1,"floor-check marker")
    diagnostic=src.replace(old,"")
    old2='std::cout << " ch" << d << "=" << (U)l;'
    require(diagnostic.count(old2)==1,"floor-output marker")
    diagnostic=diagnostic.replace(old2,'std::cout << " ch" << d << "=" << (U)l << ":" << (U)h;')
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)/'toy.cpp';b=Path(t)/'toy';p.write_text(diagnostic)
        subprocess.run(['g++','-O3','-std=c++17',f'-DCENSUS_P={P}',str(p),'-o',str(b)],check=True)
        out=subprocess.check_output([str(b)],text=True)
    require(out.splitlines()[0]==f'CENSUS {len(records)}','census prime count')
    keys=set();ambiguous=0
    for l in out.splitlines()[1:]:
        toks=l.split()
        require(toks[0]=='RES','row header')
        v=dict(tok.split('=') for tok in toks[1:])
        q,pool,mode=int(v['q']),v['pool'],MODES.index(v['mode'])
        require((q,pool,mode) not in keys,'duplicate');keys.add((q,pool,mode))
        exp=peel(q,pool,mode,records)
        got=tuple(int(v[k]) for k in NAMES)
        require(got==exp[:len(NAMES)],f'{q},{pool},{mode} {got} != {exp[:len(NAMES)]}')
        for d in range(3):
            lo,hi=map(int,v[f'ch{d}'].split(':'))
            require(lo<=exp[len(NAMES)+d]<=hi and hi-lo<=1,'bracket mismatch')
            ambiguous+=lo!=hi
    require(keys==KEYS,'missing keys')
    print(f'PASS cutoff {P}: {len(records)} direct joint orders; all {len(keys)} rows, {len(keys)*len(NAMES)} noncharge integers, {len(keys)*3} exact Fraction floor inclusions; {ambiguous} toy-only ambiguous brackets (production rejects)')
if __name__=='__main__':
    src=Path(sys.argv[1]).read_text()
    for P in (500,5000):
        test(src,P)
