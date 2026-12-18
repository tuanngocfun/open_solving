"""Exact directional rank caps, retaining the published Cube61 stage budgets."""
from fractions import Fraction as F
from math import isqrt,gcd
from functools import lru_cache
from pathlib import Path
from check_deep_ledger import budgets

N=65536
sch=dict(tuple(map(int,r.split())) for r in Path("schedule.tsv").read_bytes().splitlines())
def fac(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    return out+[n] if n>1 else out
def slope(p,e,q):
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    assert (a,b)!=(1,1)
    if a==1:return q
    return next(i for i in range(q) if pow(a,i,p)==b)
def lam(q):return F(100,100-sch.get(q,30))
refs={q:slope(p,e,q) for q,p,e in [(7,71,35),(11,23,11),(23,47,23)]}
assert lam(5)==F(5,4)
for q in sch:
    assert (lam(q)*(F(q,q-1) if q in refs else 1))**4<=q
assert lam(67)**4<5
prime=bytearray(b'\1')*(24*N+2); prime[0]=prime[1]=0
for p in range(2,isqrt(len(prime)-1)+1):
    if prime[p]:prime[p*p::p]=b'\0'*len(prime[p*p::p])
ranks=[[],[],[],[],[],[]]
s5=slope(71,35,5)
assert slope(13,12,3)==1 and slope(13,12,2)==0
anchors=((5,4),(7,6),(13,12),(17,16),(19,18),(37,36),(73,36),(97,48))
def anchor_cut(p,e):
    save=F(0)
    s2,s3=slope(p,e,2),slope(p,e,3)
    for a,d in anchors:
        if s2==slope(a,d,2):continue
        if d%3:
            save=max(save,F(1,d))
        elif s3==slope(a,d,3):
            if d%9:
                save=max(save,F(3,d))
            elif e%9:
                save=max(save,F(3,d))
    return 1-save

AP=tuple(p for p,_ in anchors)
AL=[{pow(x,6 if p in (73,97) else 3,p) for x in range(1,p)} for p in AP]
MOD=[([pow(2,x,p) for x in range(144)],[pow(3,y,p) for y in range(144)]) for p in AP]
def coeff(p,e,d,r):
    x,y=pow(2,e//d,p),pow(3,e//d,p)
    if pow(x,d//r,p)!=1: return (1,next(k for k in range(d) if pow(x,k,p)==y))
    assert pow(y,d//r,p)!=1
    return (next(k for k in range(d) if pow(y,k,p)==x),1)
# Precompute targets so each projected type needs only membership tests.
GRID=[(x,y,tuple(X[x]*Y[y]%p for p,(X,Y) in zip(AP,MOD)))
      for x in range(144) for y in range(144) if x%3 or y%3]
@lru_cache(None)
def joint_cut(d2,d3,A,B):
    a,b=A; c,d=B
    masks=[dict.fromkeys(t,0) for t in AL]; n=0
    for x,y,targets in GRID:
        if (a*x+b*y)%d2 or (c*x+d*y)%d3: continue
        bit=1<<n; n+=1
        for i,t in enumerate(targets):
            if t in masks[i]: masks[i][t] |= bit
    groups=[]
    for row in masks:
        opts=set(row.values())
        if 0 not in opts: groups.append(sorted(x for x in opts if not any(x!=y and x|y==x for y in opts)))
    groups.sort(key=len); best=n+1
    def run(i,u):
        nonlocal best
        if u.bit_count()>=best:return
        if i==len(groups):best=u.bit_count(); return
        for x in groups[i]:run(i+1,u|x)
    run(0,0)
    assert n == 256*54//(d2*d3) and 0<=best<=n
    return F(n-best,n)
def cut_of_row(p,e):
    d2,d3=gcd(e,16),gcd(e,9)
    return joint_cut(d2,d3,coeff(p,e,d2,2),coeff(p,e,d3,3))
for n in range(1,N+1):
    e,p=12*n,24*n+1
    if not prime[p]:continue
    P=fac(e)
    if max(P)<=31:continue
    if any(pow(g,e,p)!=1 for g in (2,3)) or any(all(pow(g,e//q,p)==1 for g in (2,3)) for q in P):continue
    cut=F(3,4) if p==1129 or slope(p,e,2)!=1 else F(15,16)
    extra_cut=F(3,4) if slope(p,e,3)==1 else cut
    ws=[F(3,4*e)*cut]*3+[F(3,4*e)*extra_cut,F(3,4*e)*anchor_cut(p,e),F(3,4*e)*cut_of_row(p,e)]
    assert ws[5]<=ws[4]
    for q in P:
        if q<5:continue
        ws=[v*lam(q) for v in ws]
        if q not in refs:continue
        ws[0]*=F(q,q-1)
        c=F(25,24) if q==7 and 5 not in P else F(q,q-1)
        ws[1]*=c
        if slope(p,e,q)==refs[q]:
            ws[2]*=c
            bonus=F(31,30) if q==7 and 5 in P and slope(p,e,5)!=s5 else c
            ws[3]*=bonus
            ws[4]*=bonus
            ws[5]*=bonus
    for j,w in enumerate(ws):ranks[j].append((w,p,max(P)))
if Path("joint_finite.log").exists():
    ls=Path("joint_finite.log").read_text().splitlines()
    terms=[tuple(map(int,r.split())) for r in ls[:-1]]
    assert [row[0] for row in terms]==[5,7,11,13,17,19,23,29]
    for q,old,new,diff in terms: assert old-new==diff>=0
    credit=sum(row[3] for row in terms)
    assert ls[-1]==f"credit {credit}" and credit==32489507793984
    ranks.append(ranks[5])
else:
    credit=0
later={}
if credit and Path("stage_gain.log").exists():
    import json
    for line in Path("stage_gain.log").read_text().splitlines():
        if not line.startswith('{"q"'):continue
        row=json.loads(line)
        if 31<=row["q"]<=61:
            d=int(row["old_ceil"])-int(row["new_ceil"])
            assert row["D"]==4000000 and d>=0
            later[row["q"]]=d
    assert sorted(later)==[31,37,41,43,47,53,59,61]
    assert sum(later.values())==1830966112011
    ranks.append(ranks[5])
for j,rs in enumerate(ranks):
    print("mode",j,"reference slopes",refs)
    for Q in [31,37,41,43,47,53,59,61]:
        R=budgets[Q]+(F(credit,10**16) if j>=6 else 0)
        if j==7:R+=F(sum(w for q,w in later.items() if q<=Q),10**16)
        acc=F(0)
        for k,(w,p,q) in enumerate(sorted((r for r in rs if r[2]>Q),reverse=True),1):
            if acc+w>=R: break
            acc+=w
        else:raise AssertionError("rank list too short")
        assert (16*w)**4*(N+1)**3>1
        assert acc<R<=acc+w
        if j==6: assert k=={31:325,37:240,41:149,43:95,47:73,53:40,59:18,61:7}[Q]
        if j==7: assert k=={31:326,37:242,41:151,43:97,47:75,53:42,59:19,61:7}[Q]
        gap=R-acc
        print(Q,k,p,w, "margin_floor_1e15", (10**15*gap.numerator)//gap.denominator)
