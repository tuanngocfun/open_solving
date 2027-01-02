from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
from math import gcd,isqrt
import json
import hashlib
ROOT=Path(__file__).resolve().parents[2]/'input'
T=ROOT/'track6_mod36_cap60000'
def check(c,m):
    if not c: raise ValueError(m)
def factor(n):
    d=2; out={}
    while d*d<=n:
        while n%d==0: out[d]=out.get(d,0)+1; n//=d
        d+=1
    if n>1:out[n]=1
    return out
def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def character(p,e,k):
    # actual modular residue; no slope convention
    return pow(2,e//k,p),pow(3,e//k,p)
def direction(p,e,q):
    a,b=character(p,e,q)
    if a==1:
        check(b!=1,'trivial image');return None
    matches=[i for i in range(q) if pow(a,i,p)==b]
    check(len(matches)==1,'nonunique direction')
    return matches[0]
raw={}
for line in (T/'order60000_pool.txt').read_text().splitlines():
    p,e=map(int,line.split())
    check(p not in raw and 3<p and prime(p) and 1<=e<=60000,'bad pool')
    check(pow(2,e,p)==pow(3,e,p)==1,'bad order')
    check(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in factor(e)),'nonminimal order')
    raw[p]=e
cross={}
for line in (ROOT/'track8_census_100k/track8_census_100k.tsv').read_text().splitlines()[1:]:
    e,p,k=map(int,line.split())
    if e<=60000: cross[p]=min(cross.get(p,e),e)
check(cross==raw,'census cross mismatch') # separate supplied table; does not replace exact GCD closure
fd={p:factor(e) for p,e in raw.items()}
live=set(raw); rounds=[]
while True:
    counts=Counter((q,j) for p in live for q,a in fd[p].items()
                   for j in range({2:5,3:3}.get(q,1),a+1))
    cuts={q:max(j for r,j in counts if r==q and counts[r,j]<r) 
          for q in {q for (q,j),c in counts.items() if c<q}}
    if not cuts: break
    rounds.append(cuts)
    live={p for p in live if not any(fd[p].get(q,0)>=j for q,j in cuts.items())}
j=json.loads((T/'opt_cap60000_freshlp_mod36.json').read_text())
Fxd={5:(4,1,3),7:(6,2,1),13:(12,1,4),19:(18,1,13)}
pts=list(product(range(36),repeat=2))
fixed=[[ (a*x+b*y)%k for x,y in pts] for k,a,b in Fxd.values()]
for (p,(k,a,b)),ls in zip(Fxd.items(),fixed):
    rr=[pow(2,x,p)*pow(3,y,p)%p for x,y in pts]
    check(len(set(zip(ls,rr)))==len(set(rr))==k,'fixed character invalid')
shifts=set(zip(*fixed))
check(len({v[:2] for v in shifts})==24,'fixed pair')
H={v[2:] for v in shifts if v[:2]==(0,0)}
todo=set(product(range(12),range(18))); reps=[]
while todo:
    a,b=min(todo); orb={((a+c)%12,(b+d)%18) for c,d in H}
    check(len(orb)==18 and orb<=todo,'orbit');todo-=orb;reps.append((0,0,a,b))
anchors={int(q):ps for q,ps in j['anchors'].items()}
killed=set(Fxd)
for q,ps in anchors.items():
    check(1<=len(ps)<q and prime(q) and q>=5,'bad group')
    check(len(ps)==len(set(ps)) and not killed.intersection(ps),'duplicate')
    check(all(p in live and max(fd[p])==q and fd[p][q]==1 for p in ps),'not triangular')
    check(len({direction(p,raw[p],q) for p in ps})==len(ps),'parallel')
    killed.update(ps)
# Compute canonical partitions by actual modular character images, normalize residue to representative index.
groups=[defaultdict(F) for _ in range(3)]
for p in sorted(live-killed):
    e=raw[p]; k=gcd(e,36); a,b=character(p,e,k)
    vals=[pow(a,x,p)*pow(b,y,p)%p for x,y in pts]
    names={}; lab=tuple(names.setdefault(v,len(names)) for v in vals)
    check(len(names)==k,'projection size')
    coef=F(k,e)
    for q,ps in anchors.items():
        if e%q==0 and (len(ps)>1 or direction(p,e,q)==direction(ps[0],raw[ps[0]],q)):
            coef*=F(q,q-len(ps)+1 if len(ps)>1 else q-1)
    group=0 if all(q in (2,3) for q in fd[p]) else 1 if gcd(e,6)==1 else 2
    groups[group][lab]+=coef
out=[]
for rep,w in zip(reps,j['weights']):
    check(len(w)==1296 and all(type(v) is int and v>=0 for v in w) and sum(w)==10**9,'weights')
    check(all(not v or all(ls[i]!=r for ls,r in zip(fixed,rep)) for i,v in enumerate(w)),'forbidden')
    vals=[]
    for group in groups:
        val=F(0)
        for lab,coef in group.items():
            masses=defaultdict(int)
            for l,v in zip(lab,w): masses[l]+=v
            val+=coef*F(max(masses.values()),10**9)
        vals.append(val)
    a,b,c=vals
    check(0<=a<=1 and 0<=b<=1,'block range')
    bound=a+b+c-a*b
    out.append({'rep':rep,'A':str(a),'B':str(b),'C':str(c),'bound':str(bound)})
worst=max(F(r['bound']) for r in out)
check(worst==F(int(j['worst_exact_num']),int(j['worst_exact_den'])) and worst<1,'bound')
print(json.dumps({'raw':len(raw),'live':len(live),'peels':[len(r) for r in rounds],'anchor_count':len(killed)-4,'anchor_coords':len(anchors),'orbits':out,'worst':str(worst)},indent=2))
