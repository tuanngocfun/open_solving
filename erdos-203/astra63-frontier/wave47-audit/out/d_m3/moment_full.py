import itertools as I, json, math
from pathlib import Path
Q=29
BASE=Path(__file__).resolve().parents[2]/'src'
DATA=json.loads((BASE/'w46/W46_S10_q29_crack/w46_s10_q29_results.json').read_text())
def comb(n,k):return math.comb(n,k) if 0<=k<=n else 0
def poly(c,d,m,x):
    if min(c,d,x)<0 or x>c+d:return 0
    return sum(comb(c,x-j)*comb(d,j)*pow(m,d-j,Q) for j in range(max(0,x-c),min(d,x)+1))%Q
def h(e,w):
    r=[1]
    for i in range(1,w+1):
        r.append(sum((-1)**(j+1)*e[j]*r[i-j] for j in range(1,i+1))%Q)
    return r
def es(S):
    e=[1]+[0]*len(S)
    for j,t in enumerate(S):
        for k in range(j+1,0,-1):e[k]=(e[k]+t*e[k-1])%Q
    return tuple(e[2:])
# Complete small root feasibility, centered, no duplicate roots.
sizes={n:[] for n in range(2,6)}
for n in sizes:
    s=set()
    for E in I.combinations(range(Q),n-1):
        z=-sum(E)%Q
        if z<=E[-1]:continue
        s.add(es(E+(z,)))
    sizes[n]=[set(t[:k] for t in s) for k in range(n-1+1)]
def feasible(e,sz,w):
    if w>=sz:
        roots=0
        for x in range(Q):
            val=1
            for j in range(1,sz+1):val=(val*x+(-1)**j*e[j])%Q
            roots+=(val==0)
        return roots==sz
    if sz not in sizes:return True
    k=min(w,sz)-1
    return tuple(e[2:k+2]) in sizes[sz][k]
def solve(M,r,n):
    A=[list(row)+[v%Q] for row,v in zip(M,r)];p=[];i=0
    for j in range(n):
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:continue
        A[i],A[k]=A[k],A[i]; inv=pow(A[i][j],-1,Q);A[i]=[x*inv%Q for x in A[i]]
        for k in range(len(A)):
            if k!=i:
                z=A[k][j];A[k]=[(x-z*y)%Q for x,y in zip(A[k],A[i])]
        p.append(j);i+=1
    if any(not any(row[:n]) and row[n] for row in A):return
    free=[j for j in range(n) if j not in p]
    for vals in I.product(range(Q),repeat=len(free)):
        x=[0]*n
        for j,v in zip(free,vals):x[j]=v
        for j,row in zip(p,A):x[j]=(row[n]-sum(row[k]*x[k] for k in free))%Q
        yield x
def check(rec):
    a,b,c,d,m=rec['canon'];al,be=Q-a,Q-b;sz=[al,be,c,d]
    terms={};cols={};mat={}; W=max(sz)
    for w in range(1,W+1):
        terms[w]=[[] for u in range(w+1)]
        for u in range(w+1):
            for da in range(w+1):
             for db in range(w-da+1):
              for dc in range(w-da-db+1):
               dd=w-da-db-dc
               v=(-1)**(dc+dd)*poly(c-dc,d-dd,m,al-1-u+da)%Q
               if v:terms[w][u].append((da,db,dc,dd,v))
        cols[w]=[k for k in range(4) if sz[k]>=w]
        mat[w]=[]
        for row in terms[w]:
            rr=[0]*4
            for da,db,dc,dd,v in row:
                t=[da,db,dc,dd]
                if w in t:
                    k=t.index(w);rr[k]=(v*((-1)**(w+1) if k<2 else 1))%Q
            mat[w].append([rr[k] for k in cols[w]])
    E=[[1]+[0]*W for _ in range(4)]
    ct=[0]*(W+1); limit=200000
    # use translations to center A,B only; verified M1 forces C,D centered.
    e1=list(solve([[r[2],r[3]] for r in mat[1]], [0]*2,2))
    if e1!=[[0,0]]:return {'status':'HOLD M1', 'e1':e1}
    def walk(w):
        if w==W+1:return True
        H=[h(E[k],w) for k in range(2)]
        rhs=[]
        for row in terms[w]:
            s=sum(v*H[0][da]*H[1][db]*E[2][dc]*E[3][dd] for da,db,dc,dd,v in row)%Q
            rhs.append(-s%Q)
        for x in solve(mat[w],rhs,len(cols[w])):
            for k,v in zip(cols[w],x):E[k][w]=v
            if w in (2,3):
                # Choose lexicographically smallest scalar translate of known e2/e3.
                # At w=2 prune all e2 orbit; w=3 only use stabilizer of e2.
                V=tuple(A[w] for A in E)
                stab=[t for t in range(1,Q) if w==2 or all(A[2]*(t*t-1)%Q==0 for A in E)]
                if V!=min(tuple(v*pow(t,w,Q)%Q for v in V) for t in stab):
                    for k in cols[w]:E[k][w]=0
                    continue
            if all(feasible(E[k],sz[k],w) for k in range(4)):
                ct[w]+=1
                if ct[w]>limit:raise TimeoutError()
                if walk(w+1):return True
            for k in cols[w]:E[k][w]=0
        return False
    try:
        live=walk(2)
        return {'status':'LIVE' if live else 'ELIM', 'count':ct,'example':E if live else None}
    except TimeoutError:return {'status':'TIMEOUT', 'count':ct}
if __name__=='__main__':
    out=[]
    for r in DATA['still_open_orbits']:
        y={'canon':r['canon'],**check(r)};out.append(y);print(y['canon'],y['status'],y.get('count'),flush=True)
        Path(__file__).with_name('moment_full_results.json').write_text(json.dumps(out,indent=2))
