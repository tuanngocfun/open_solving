import math, json, csv, itertools, collections, os
from pathlib import Path
root=Path('/tmp/w105audit/src')
out=Path(__file__).parent
L=1057002999212160000
n=2000
allmask=(1<<n)-1
sieve=bytearray(b'\1')*5000001
sieve[:2]=b'\0\0'
for p in range(2,math.isqrt(5000000)+1):
    if sieve[p]:sieve[p*p::p]=b'\0'*((5000000-p*p)//p+1)
primes=[p for p in range(5,5000001) if sieve[p]]
def order(p,b):
    m=p-1;x=m
    for d in range(2,math.isqrt(x)+1):
        if x%d:continue
        while x%d==0:x//=d
        while m%d==0 and pow(b,m//d,p)==1:m//=d
    if x>1:
        while m%x==0 and pow(b,m//x,p)==1:m//=x
    return m
candidates=[]
for p in primes:
    if pow(2,L,p)==pow(3,L,p)==1:
        a,b=order(p,2),order(p,3)
        candidates.append((p,a,b,math.lcm(a,b)))
src_tsv=[tuple(map(int,r)) for r in list(csv.reader(open(root/'w103_ultra_hp19_pool_5m.tsv'),delimiter='\t'))[1:]]
assert candidates==src_tsv
print("complete sieve",len(candidates),flush=True)
# Determine exact all-prime census without relying on report's supplied values:
# each G(e) stripped by deterministic trial division and residue 1 check.
census={}
for e in range(1,301):
    x=math.gcd(2**e-1,3**e-1)
    for p in primes:
        if p*p>x:break
        if x%p==0:
            while x%p==0:x//=p
            census.setdefault(p,e)
    if x>1:
        assert x<=5000000 and sieve[x]
        census.setdefault(x,e)
global_rows=[]
for p,e in sorted(census.items(),key=lambda pe:(pe[1],pe[0])):
    a,b=order(p,2),order(p,3)
    assert e==math.lcm(a,b)
    global_rows.append((p,a,b,e))
assert len(global_rows)==82
for e in range(1,301):
    x=math.gcd(2**e-1,3**e-1)
    for p,d in census.items():
        assert (x%p==0)==(e%d==0)
        while x%p==0:x//=p
    assert x==1
print("global census", len(global_rows),max(census),flush=True)
def fibres(rows,cols):
    pts=[2**(i//cols)*3**(i%cols) for i in range(n)]
    ans={}
    for p,*_ in rows:
        d={}
        for i,v in enumerate(pts):
            r=v%p;d[r]=d.get(r,0)|(1<<i)
        vals=list(d.values())
        ans[p]=(max(v.bit_count() for v in vals), sorted([(v.bit_count(),v) for v in vals if v.bit_count()>1 or p in (5,7,11,13)],reverse=True))
    return ans
def all_centers(f):
    options=[[0]+[v for _,v in f[p][1]] for p in (5,7,11,13)]
    return [a|b|c|d for a,b,c,d in itertools.product(*options)]
def bound_cases(f, rows, groups):
    centers=all_centers(f)
    counts=[len(g) for g in groups]
    ps=[{r[0] for r in g} for g in groups]
    H=[sum(f[p][0] for p in g) for g in ps]
    S=[sum(f[p][0]==1 for p in g) for g in ps]
    # all centre primes included in every group
    for g in ps:assert {5,7,11,13}<=g
    heavies=[(p,f[p][1],[j for j,g in enumerate(ps) if p in g]) for p in f if p not in (5,7,11,13) and f[p][0]>1]
    best=[-1]*len(groups);cnt=[0]*len(groups)
    for u in centers:
        r=allmask^u; assert r
        vals=[u.bit_count()+s for s in S]
        for p,ff,ii in heavies:
            m=1
            for k,v in ff:
                if k<=m:break
                m=max(m,(r&v).bit_count())
            for j in ii:vals[j]+=m
        for j,v in enumerate(vals):
            if v>best[j]:best[j]=v;cnt[j]=1
            elif v==best[j]:cnt[j]+=1
    return [dict(population=a,singleton=b,H=c,B=d,maximizers=e) for a,b,c,d,e in zip(counts,S,H,best,cnt)]
f=fibres(candidates,45)
groups=[[r for r in candidates if r[0]<=q] for q in (100000,500000,1000000,2000000,5000000)]+[[r for r in candidates if r[3]<=q] for q in (100,200)]
res=bound_cases(f,candidates,groups)
print("5M fan",res,flush=True)
gs={}
for cols in (45,50):
    ff=fibres(global_rows,cols)
    gs[cols]=bound_cases(ff,global_rows,[[r for r in global_rows if r[3]<=M] for M in (60,80,100,118,119,120,121,122,140,160,180,200,240,300)])
    print("global bound cols",cols,gs[cols],flush=True)
report=json.load(open(root/'track6_joint_order_report.json'))
assert [(int(r['p']),r['o2'],r['o3'],r['e']) for r in report['global_primes_le_300']]==global_rows
for row,exp in zip(res,report["reconciliation_5m"]["cases"]):
    assert all(row[k]==exp[k] for k in row)
ms=[60,80,100,118,119,120,121,122,140,160,180,200,240,300]
for cols in gs:
    for m,row in zip(ms,gs[cols]):
        if m in [60,80,100,120,140,160,180,200,240,300]:
            exp=next(r for r in report["global_census_summary"]["snapshots"] if r["M"]==m)
            expected=exp["grid_1x1_2000" if cols==45 else "grid_40x50"]
            assert row["population"]==exp["primes"]
            assert all(row[k]==expected[k] for k in row if k!="population")
        if 118<=m<=122:
            exp=next(r for r in report["global_census_summary"]["m_crit_bracket_grid1"] if r["M"]==m)
            assert row["B"]==exp["B_grid1" if cols==45 else "B_40x50"]
    assert gs[cols][4]["B"]<2000<=gs[cols][5]["B"]
json.dump({"5m":res,"global":gs,"global_rows":global_rows,"M":ms},open(out/'independent.json','w'),indent=2)
print("PASS all cases")
