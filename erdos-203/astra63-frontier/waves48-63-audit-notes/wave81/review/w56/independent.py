"""Independent finite test with coefficient convolution and exact square-class enumeration."""
import json, math
from collections import Counter
from itertools import product
from functools import lru_cache
@lru_cache(50000)
def conv(c,d,m,q):
    if c<0 or d<0:return ()
    p=[1]
    for h in [1]*c+[m]*d:
        v=[0]*(len(p)+1)
        for j,a in enumerate(p):v[j]=(v[j]+a)%q;v[j+1]=(v[j+1]+a*h)%q
        p=v
    return tuple(p)
def cf(sh,k,t,m,q,ds):
    a,b,c,d=sh
    u=a-1-k+t+ds[0];v=b-1-t+ds[1]
    p=conv(c-ds[2],d-ds[3],m,q)
    return p[v] if u>=0 and v>=0 and u+v==len(p)-1 else 0
def mat(sh,k,m,q):
    return [[cf(sh,k,t,m,q,tuple(k*(i==j) for i in range(4))) for j in range(4)] for t in range(k+1)]
def eliminate(A,b,q):
    # Column echelon reduction using independently maintained basis vectors, not row RREF.
    basis={}
    for j,x in enumerate(zip(*A)):
        v=list(x);e=[int(i==j) for i in range(len(A[0]))]
        for i,(w,f) in sorted(basis.items()):
            z=v[i];v=[(a-z*t)%q for a,t in zip(v,w)];e=[(a-z*t)%q for a,t in zip(e,f)]
        i=next((i for i,x in enumerate(v) if x%q),None)
        if i is None: continue
        z=pow(v[i]%q,-1,q);basis[i]=([x*z%q for x in v],[x*z%q for x in e])
    v=[x%q for x in b]; e=[0]*len(A[0])
    for i,(w,f) in sorted(basis.items()):
        z=v[i];v=[(a-z*t)%q for a,t in zip(v,w)];e=[(a+z*t)%q for a,t in zip(e,f)]
    return len(basis),not any(v),e,tuple(v)
def slots(sh,k,M): return [i for i,n in enumerate(sh) if n>=k],[[v for i,v in enumerate(row) if sh[i]>=k] for row in M]
def eval_known(sh,w,m,q,H):
    # derive A reciprocal tail by series inversion: E_j=0 above a, H E=1
    out=[]
    for t in range(w+1):
        z=0
        for ds in product(range(w),repeat=4):
            if sum(ds)!=w:continue
            z+=math.prod(H[j][ds[j]] for j in range(4))*cf(sh,w,t,m,q,ds)
        out.append(-z%q)
    return out
def nullvec(A,q):
    n=len(A[0]);r,_,_,_=eliminate(A,[0]*len(A),q)
    if n-r!=1:return r,None
    for j in range(n):
        AA=[row[:j]+row[j+1:] for row in A];r0,ok,v,_=eliminate(AA,[-row[j] for row in A],q)
        if ok and r0==n-1:return r,v[:j]+[1]+v[j:]
    raise ValueError('no kernel')
def add_tail(H,k,a,q):
    # reciprocal A h_k if k>a, h0=1, E_j computed from earlier h_j
    if k<=a:return 0
    E=[1]
    for j in range(1,k):E.append(-sum(H[0][i]*E[j-i] for i in range(1,j+1))%q)
    return -sum(H[0][i]*E[k-i] for i in range(1,k))%q
def rhs(sh,w,m,q,H,M):
    z=eval_known(sh,w,m,q,H)
    extra=add_tail(H,w,sh[0],q)
    return [(x-extra*r[0])%q for x,r in zip(z,M)]
def run():
    counts=Counter(); by=Counter(); wins=[]
    for a in range(3,12):
        for d in range(2,(a+9)//2+1):
            sh=(a,11,a+9-d,d); a,b,c,d=sh
            for q in range(max(sh)+1,308):
                if any(q%i==0 for i in range(2,math.isqrt(q)+1)):continue
                for m in range(2,q):
                    if cf(sh,0,0,m,q,(0,0,0,0)):continue
                    M2=mat(sh,2,m,q);r,h2=nullvec(M2,q)
                    if r!=3:continue
                    M4=mat(sh,4,m,q);act4,A4=slots(sh,4,M4)
                    H=[[1,0,x,0,0,0,0] for x in h2]
                    r,ok,v,_=eliminate(A4,rhs(sh,4,m,q,H,M4),q)
                    if not ok:continue
                    counts['w4_consistent']+=1
                    if r!=len(act4):raise ValueError('W4 not unique')
                    for j,x in zip(act4,v):H[j][4]=x
                    if a<4:H[0][4]=add_tail(H,4,a,q)
                    # direct D degree constraints at v3; source relaxes if d=2
                    M3=mat(sh,3,m,q);act3,A3=slots(sh,3,M3)
                    r,h3=nullvec(A3,q)
                    n=len(act3)
                    if r<n-1:raise ValueError('M3 nullity >1')
                    hv=[0]*4
                    if r==n-1:
                        for j,x in zip(act3,h3):hv[j]=x
                    M5=mat(sh,5,m,q);_,A5=slots(sh,5,M5)
                    M6=mat(sh,6,m,q);_,A6=slots(sh,6,M6)
                    # quotient consistency of W5 ts and W6 t^3 + s^2, derive via three direct substitutions
                    for j,x in enumerate(hv):H[j][3]=x
                    _,can5,_,_=eliminate(A5,rhs(sh,5,m,q,H,M5),q)
                    for j in range(4):H[j][3]=0
                    _,can0,_,u=eliminate(A6,rhs(sh,6,m,q,H,M6),q)
                    if can0:possible=True
                    elif r==n or not can5:possible=False
                    else:
                        for j,x in enumerate(hv):H[j][3]=x
                        _,_,_,v=eliminate(A6,rhs(sh,6,m,q,H,M6),q)
                        # v-u residual of s^2; check square class reps of t, since every nonzero t scales to one of two classes
                        vv=[(y-x)%q for x,y in zip(u,v)]
                        nonsq=next(i for i in range(2,q) if pow(i,(q-1)//2,q)==q-1)
                        possible=any(all((pow(t,3,q)*x+s*s*y)%q==0 for x,y in zip(u,vv)) for t in (1,nonsq) for s in range(q))
                    key='remaining' if possible else 'eliminated';counts[key]+=1;by[(sh,key)]+=1
                    if possible:wins.append([list(sh),q,m])
    print(json.dumps({'counts':dict(counts),'by_shape':[{'shape':sh,'result':k,'n':n} for (sh,k),n in sorted(by.items())],'remaining_cases':wins},indent=2))
if __name__=='__main__':run()
