"""Exact arithmetic diagnostic. The frozen sparse tables are NOT a complete bounded-order census."""
import ast,json,sys,types
import numpy as np
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
W3=ROOT/'w3input/erdos203_wave3_release'
W4=ROOT/'w4input/erdos203_wave4_master_release'
C=json.loads((W3/'certificates/cert_cube_5091.json').read_text())
M=json.loads((W4/'manifests/cube_m12_125k_manifest.json').read_text())
old=json.loads((W3/'manifests/cube_fine_100k_summary.json').read_text())
L=10**9
R=C['real_rows']
P={(int(x['p']),x['e']) for x in R}
assert len(P)==6469 and max(e for p,e in P)==99760
new=json.loads((W3/'census/extra_allgroups_125k.json').read_text())
omitted=sorted((e,p) for p,e in new if e<=100000 and (p,e) not in P)
assert len(omitted)==1760
print('100k pilot pool:',len(R),'max_order',max(e for p,e in P),'missing rows already known from 125k:',len(omitted),'first',omitted[:5])
print('first omission (prime,order)=(595967,42569), independently checked divisibility and proper divisor.')
for e,p in omitted[:1]:
 assert p==595967 and e==42569 and p%e==1 and pow(2,e,p)==pow(3,e,p)==1
 from math import isqrt
 assert all(p%d for d in range(2,isqrt(p)+1)) and all(e%d for d in range(2,isqrt(e)+1)) # e prime; 2 != 1 mod p

# Load the pinned baseline with its already validated 730 rows.
sys.path[:0]=[str(ROOT/'mod3_release/publish/replay/mod144')]
src=ROOT/'mod3_release/publish/replay/mod144/frontier_base.py'
code=src.read_text()
token='known_extra=dict(more(EEXT))'
assert code.count(token)==1
mod=types.ModuleType('frontier_base')
mod.__file__=str(src)
mod.__dict__['_rows730']={int(r['p']):r['e'] for r in R if 35000 < r['e'] <=40000}
sys.modules[mod.__name__]=mod
exec(compile(code.replace(token,'known_extra=_rows730'),str(src),'exec'),mod.__dict__)
import frontier_base as f
extended=list(R)
O={p:e for e,p in omitted}
for p,e,b,t,c,lock in f.finite_profiles(tuple(sorted(O.items()))):
    if p not in O:continue
    g,a,d=f.profile(p,e)
    c*=F(g,t[0])
    extended.append(dict(p=str(p),e=e,group=b,g=g,a=a,d=d,locked=lock,c_num=str(c.numerator),c_den=str(c.denominator)))
assert len(extended)==6469+1760
AT=tuple((a['g'],a['a'],a['b']) for a in C['anchors_base'])
def Fcharge(rep, law, locked, rows):
    pts=[(x,y) for x,y in product(range(144),repeat=2) if (x%3 or y%3) and all((a*x+b*y)%g!=v for v,(g,a,b) in zip(rep,AT))]
    ls=[(x%12)*12+y%12 for x,y in pts]
    counts=Counter(ls)
    if law is None:
        w=[1]*len(pts)
    else:
        W={int(s):z for s,z in law.items()}
        assert set(W)==set(counts) and all(type(z) is int and z>=0 for z in W.values())
        d=lcm(*counts.values())
        w=[W[s]*(d//counts[s]) for s in ls]
    W=sum(w)
    xx,yy=np.asarray(pts,dtype=np.int64).T
    ww=np.asarray(w,dtype=np.int64) if W<2**63 else None
    @lru_cache(None)
    def cap(g,a,d,lock):
        if ww is None:
            hist=[0]*g
            for (x,y),z in zip(pts,w):hist[(a*x+d*y)%g]+=z
        else:
            hist=np.zeros(g,dtype=np.int64)
            np.add.at(hist,(a*xx+d*yy)%g,ww)
        return int(max(hist[::3] if lock and g%3==0 else hist))
    sums=[0,0,0]
    for x in rows:
        g,a,d,j,lock=(x[k] for k in ('g','a','d','group','locked'))
        c=F(int(x['c_num']),int(x['c_den']))*F(cap(g,a,d,lock and locked),W)
        sums[j]+=-(-(L*c.numerator)//c.denominator)
    a,b,c=sums
    aa,bb=min(L,a),min(L,b)
    return L*(aa+bb+c)-aa*bb,sums

out=[]
newlaws={tuple(o['rep']):dict(zip(o['slice_labels'],o['slice_mass_integers'])) for o in M['orbits'].values()}
for repstr, e in old['m12']['orbits'].items():
    rep=ast.literal_eval(repstr)
    for mode,law in [('uniform',None),('Wave3 frozen m12',e['weights']),('Wave4 frozen m12',newlaws[rep])]:
        z,s=Fcharge(rep,law,True,R)
        zz,ss=Fcharge(rep,law,True,extended)
        out.append((rep,mode,z,zz))
        print(rep,mode,'locked100k-archive',z,'locked+1760',zz,'groups',ss,flush=True)
for mode in sorted(set(x[1] for x in out)):
    v=[(r,z,zz) for r,m,z,zz in out if m==mode]
    assert len(v)==16
    for k in [1,2]:
        print(mode,'pool',k,'passes',sum(x[k]<L**2 for x in v),'of16','binding',max(v,key=lambda x:x[k]))
print('Scores are exact diagnostics only: dropping unlisted bounded-order rows is not allowed.')
