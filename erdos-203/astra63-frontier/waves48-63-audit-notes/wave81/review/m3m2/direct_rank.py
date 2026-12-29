import json,os
from pathlib import Path
from math import comb
base=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
def coef(c,d,k,m,q):
    if min(c,d,k)<0 or k>c+d:return 0
    return sum(comb(c,k-i)*comb(d,i)*pow(m,i,q) for i in range(d+1) if 0<=k-i<=c)%q
def rank(rows,q):
    rows=[list(r) for r in rows]; nr=len(rows); nc=len(rows[0]);r=0
    for j in range(nc):
        p=next((i for i in range(r,nr) if rows[i][j]%q),None)
        if p is None:continue
        rows[r],rows[p]=rows[p],rows[r];iv=pow(rows[r][j]%q,-1,q)
        rows[r]=[(x*iv)%q for x in rows[r]]
        for i in range(r+1,nr):
            fac=rows[i][j]
            rows[i]=[(x-fac*y)%q for x,y in zip(rows[i],rows[r])]
        r+=1
        if r==nr:break
    return r
def matrix(s,m,q,w):
    a,b,c,d=s
    out=[]
    for t in range(w+1):
        x=a-1-w+t;y=b-1-t
        def K(u,v,i,j):
            return coef(i,j,v,m,q) if min(u,v,i,j)>=0 and u+v==i+j else 0
        row=[K(x+w,y,c,d),K(x,y+w,c,d),K(x,y,c-w,d),K(x,y,c,d-w)]
        out.append([v for v,n in zip(row,s) if n>=w])
    return out
v=json.loads((base/'wave76/review/rank/m2-support-ledger.json').read_text())['keys']
ranks={}
for row in v:
    sh=row['shape'];q=int(row['q']);m=int(row['m'])
    if coef(sh[2],sh[3],sh[1]-1,m,q):raise ValueError('not K0 root')
    r=rank(matrix(sh,m,q,2),q)
    if r>=3:raise ValueError('rank mismatch')
    ranks[r]=ranks.get(r,0)+1
data=json.loads(Path(__file__).with_name('t03.json').read_text())
v3=[(r['shape'],int(r['q']),int(r['m'])) for r in data['finite_root_details']]
v3 += [(row['shape'],r['q'],r['m']) for row in data['a3_generic_results'] for r in row.get('outcomes',[])]
if len(set((tuple(sh),q,m%q) for sh,q,m in v3))!=112:raise ValueError('duplicate root')
for sh,q,m in v3:
    if coef(sh[2],sh[3],sh[1]-1,m,q): raise ValueError('not K0 root')
    if rank(matrix(sh,m,q,3),q)!=sum(n>=3 for n in sh)-1:raise ValueError('rank/nullity mismatch')
print(json.dumps({'M2_rank_distribution':ranks,'M3_unique_legal_rank_drop_roots':len(v3)}))
