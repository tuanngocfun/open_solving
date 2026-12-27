"""Exact active-slot F_q recurrence. Scope: the ten reported h1=0, v2!=0 cases."""
from itertools import product
from math import comb
from functools import lru_cache
CASES=[(4,(4,11,7,6),13,2),(19,(7,11,9,7),17,9),(25,(8,11,10,7),17,9),(25,(8,11,10,7),19,10),(31,(9,11,11,7),19,10),(33,(9,11,9,9),19,2),(33,(9,11,9,9),19,10),(40,(10,11,10,9),19,10),(48,(11,11,10,10),13,3),(48,(11,11,10,10),13,9)]
@lru_cache(None)
def K(u,v,c,d,m,q):
    if min(u,v,c,d)<0 or u+v!=c+d:
        return 0
    return sum(comb(c,v-s)*comb(d,s)*pow(m,s,q) for s in range(d+1) if 0<=v-s<=c)%q
def mat(t,w,m,q):
    a,b,c,d=t
    return [[K(a-1-w+j+w*(i==0),b-1-j+w*(i==1),c-w*(i==2),d-w*(i==3),m,q) for i in range(4)] for j in range(w+1)]
def lin(M,rhs,q,act):
    A=[[row[j]%q for j in act]+[r%q] for row,r in zip(M,rhs)]
    piv=[];r=0;n=len(act)
    for j in range(n):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:
            continue
        A[r],A[k]=A[k],A[r]
        inv=pow(A[r][j],-1,q)
        A[r]=[x*inv%q for x in A[r]]
        for k in range(len(A)):
            if k!=r:
                coeff=A[k][j]
                A[k]=[(x-coeff*y)%q for x,y in zip(A[k],A[r])]
        piv.append(j);r+=1
    if any(not any(row[:n]) and row[n] for row in A):
        return []
    free=[i for i in range(n) if i not in piv]
    sol=[]
    for v in product(range(q),repeat=len(free)):
        x=[0]*n
        for j,y in zip(free,v):
            x[j]=y
        for i,j in enumerate(piv):
            x[j]=(A[i][n]-sum(A[i][k]*x[k] for k in free))%q
        out=[0]*4
        for k,j in enumerate(act):
            out[j]=x[k]
        sol.append(tuple(out))
    return sol
def rhs(t,w,m,q,state):
    a,b,c,d=t
    rows=[0]*(w+1)
    possible=[[(deg,vs[i]) for deg,vs in state.items() if vs[i]] for i in range(4)]
    for terms in product(*possible):
        ds=[p[0] for p in terms]
        if sum(ds)!=w:
            continue
        da,db,dc,dd=ds
        v=terms[0][1]*terms[1][1]*terms[2][1]*terms[3][1]%q
        for j in range(w+1):
            rows[j]=(rows[j]-v*K(a-1-w+j+da,b-1-j+db,c-dc,d-dd,m,q))%q
    return rows
def main():
    for idx,t,q,m in CASES:
        first=lin(mat(t,2,m,q),[0]*3,q,range(4))
        states=[{0:(1,)*4,2:v} for v in first if any(v)]
        counts=[len(states)]
        if len(states)!=q-1:
            raise RuntimeError('kernel dimension mismatch')
        for w in range(3,21):
            act=[i for i in range(4) if t[i]>=w]
            M=mat(t,w,m,q)
            new=[]
            for st in states:
                for v in lin(M,rhs(t,w,m,q,st),q,act):
                    new.append({**st,w:v})
            states=new;counts.append(len(states))
            if not states or len(states)>500000:
                break
        if states:
            raise RuntimeError('not eliminated')
        print(idx,t,q,m,'w2..w'+str(w),counts,flush=True)
if __name__=="__main__":
    main()
