import itertools as I, json, math, time
from pathlib import Path
Q=31
BASE=Path(__file__).resolve().parents[2]/'src'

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
    if sz not in sizes or e[1]!=0:return True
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
    ct=[0]*(W+1); limit=20000; deadline=time.monotonic()+2.5
    # use translations to center A,B only; verified M1 forces C,D centered.
    e1=list(solve([[r[2],r[3]] for r in mat[1]], [0]*2,2))
    # A and B centered by translations; if C,D not forced centered enumerate actual e1 orbits.
    e1=[v for v in e1 if tuple(v)==min(tuple(x*t%Q for x in v) for t in range(1,Q))]
    def walk(w):
        if time.monotonic()>deadline:raise TimeoutError()
        if w==W+1:
            sets=[]
            for k,n in enumerate(sz):
                S=[]
                for x in range(Q):
                    val=1
                    for j in range(1,n+1):val=(val*x+(-1)**j*E[k][j])%Q
                    if val==0:S.append(x)
                if len(S)!=n:raise ValueError('not split')
                sets.append(S)
            A,B,C,D=sets
            return all((x+y)%Q in C or (x+m*y)%Q in D for x in A for y in B)
        H=[h(E[k],w) for k in range(2)]
        rhs=[]
        for row in terms[w]:
            s=sum(v*H[0][da]*H[1][db]*E[2][dc]*E[3][dd] for da,db,dc,dd,v in row)%Q
            rhs.append(-s%Q)
        for x in solve(mat[w],rhs,len(cols[w])):
            if time.monotonic()>deadline:raise TimeoutError()
            for k,v in zip(cols[w],x):E[k][w]=v
            if w in (2,3):
                # Choose lexicographically smallest scalar translate of known e2/e3.
                # At w=2 prune all e2 orbit; w=3 only use stabilizer of e2.
                V=tuple(A[w] for A in E)
                stab=[t for t in range(1,Q) if all(A[j]*(pow(t,j,Q)-1)%Q==0 for A in E for j in range(1,w))]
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
        live=False
        for C1,D1 in e1:
            E[2][1]=C1; E[3][1]=D1
            if walk(2):live=True;break
        return {'status':'LIVE' if live else 'ELIM', 'count':ct,'example':E if live else None}
    except TimeoutError:return {'status':'TIMEOUT', 'count':ct}

def det(a,b):return a[0]*b[1]-a[1]*b[0]
def transform(m,p):
    U,V,W,Z=[[(1,0),(0,1),(1,1),(1,m)][k] for k in p]
    return det(U,Z)*det(W,V)*pow(det(Z,V)*det(U,W)%Q,-1,Q)%Q
P=list(I.permutations(range(4))); M={m:[transform(m,p) for p in P] for m in range(2,Q)}
def orbit(T):return {tuple(T[i] for i in p)+(m,) for p,m in zip(P,M[T[-1]])}
def canon(T):return min(orbit(T),key=lambda t:(-t[0],-t[1],-t[2],-t[3],t[4]))
def H(T):
    a,b,c,d,m=T
    return poly(c,d,m,Q-1-a)
def census():
    out=set()
    for a,b,c in I.product(range(1,Q),repeat=3):
        d=2*Q-2-a-b-c
        if not 1<=d<=c<=b<=a:continue
        for m in range(2,Q):
            t=(a,b,c,d,m)
            if H(t)==0 and all(H(z)==0 for z in orbit(t)):out.add(canon(t))
    return out
def parity():
    out=set()
    for r in range(1,(Q+1)//2):
        for s in range(r,(Q+1)//2):
            Ac=set(range(2*r,Q)); Bc=set(range(2*s,Q))
            C={(2*j+1)%Q for j in range(r+s-1)}
            D={2*j%Q for j in range(-(s-1),r)}
            if len(Ac)+len(Bc)+len(C)+len(D)!=2*Q-2:raise ValueError('line count')
            if not all(x in Ac or y in Bc or (x+y)%Q in C or (x-y)%Q in D for x,y in I.product(range(Q),repeat=2)):raise ValueError('uncovered')
            out.add(canon(tuple(map(len,(Ac,Bc,C,D)))+(Q-1,)))
    return out
def run():
    source=json.loads((Path(__file__).parent.parent/'x_q31/census.json').read_text())
    allc=set(map(tuple,source['H_blind']));par=set(map(tuple,source['parity']))
    previous=set(map(tuple,source['selected']))
    if not par<=allc:raise ValueError('parity outside census')
    candidates=sorted(allc-par,key=lambda t:(min(Q-t[0],Q-t[1],t[2],t[3]),t))
    small=sorted(map(tuple,json.loads((Path(__file__).parent.parent/'x_q31_full/summary.json').read_text())['remaining']))
    # deterministic select evenly spaced 40 cases among min=3/4
    selected=small
    if len(set(selected))!=len(selected):raise ValueError('sample')
    out=[]
    p=Path(__file__).parent
    (p/'census.json').write_text(json.dumps({'Q':Q,'H_blind':sorted(allc),'parity':sorted(par),'selected':selected},indent=2))
    print('CENSUS',len(allc),'PARITY',len(par),'REMAIN',len(candidates),'MIN3/4',len(small),flush=True)
    start=time.monotonic()
    for t in selected:
        if time.monotonic()-start>85:break
        y={'canon':t,**check({'canon':t})};out.append(y);print(t,y['status'],y.get('count'),flush=True)
        (p/'finals31_results.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
