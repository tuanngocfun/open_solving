"""Independent W4 peer check by direct polynomial multiplication and modular minors."""
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from collections import Counter
import json

@lru_cache(None)
def homogeneous(c,d,m,q):
    if min(c,d)<0:return ()
    p=[1]
    for t in [1]*c+[m]*d:
        r=[0]*(len(p)+1)
        for i,v in enumerate(p):
            r[i]=(r[i]+v)%q
            r[i+1]=(r[i+1]+t*v)%q
        p=r
    return tuple(p)
def C(a,b,c,d,m,q):
    p=homogeneous(c,d,m,q)
    if not p or a<0 or b<0 or a+b!=len(p)-1:return 0
    return p[b]
def det(A,q):
    if len(A)==1:return A[0][0]%q
    return sum((-1)**j*A[0][j]*det([row[:j]+row[j+1:] for row in A[1:]],q) for j in range(len(A)))%q
def rank(A,q):
    nr,nc=len(A),len(A[0])
    for sz in range(min(nr,nc),0,-1):
        for rs in combinations(range(nr),sz):
            for cs in combinations(range(nc),sz):
                if det([[A[i][j] for j in cs] for i in rs],q):return sz
    return 0
def at(shape,m,q,w,r,f):
    a,b,c,d=shape
    return C(a-1-w+r+f[0],b-1-r+f[1],c-f[2],d-f[3],m,q)
shape_list=[(a,11,c,d) for a,c,d in product(range(3,12),range(2,19),range(2,19)) if c+d==a+9 and c>=d]
counts=Counter()
byshape=Counter()
for sh in shape_list:
    a,b,c,d=sh
    for q in range(max(sh)+1,150):
        if any(q%i==0 for i in range(2,isqrt(q)+1)):continue
        for m in range(2,q):
            if C(a-1,b-1,c,d,m,q): continue
            tw=[[at(sh,m,q,2,r,tuple(2 if i==j else 0 for i in range(4))) for j in range(4)] for r in range(3)]
            if rank(tw,q)!=3:continue
            # Independent null vector from signed cofactors.
            h=[(-1)**j*det([row[:j]+row[j+1:] for row in tw],q)%q for j in range(4)]
            ref=[-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]
            if not any(h) or any((h[i]*ref[j]-h[j]*ref[i])%q for i in range(4) for j in range(4)):
                raise ValueError((sh,q,m,"kernel mismatch"))
            active=[j for j,n in enumerate(sh) if n>=4]
            A=[];B=[]
            for r in range(5):
                row=[at(sh,m,q,4,r,tuple(4 if i==j else 0 for i in range(4))) for j in range(4)]
                # Build terms of total 4 by independent enumeration.
                nonlinear=0
                for f in product((0,2),repeat=4):
                    if sum(f)!=4:continue
                    value=1
                    for i in range(4):
                        if f[i]:value=value*h[i]%q
                    nonlinear+=value*at(sh,m,q,4,r,f)
                # Reciprocal coefficient at weight four for any reciprocal family of size <4.
                nonlinear+=sum(row[j]*h[j]**2 for j in (0,1) if sh[j]<4)
                A.append([row[j] for j in active]);B.append(A[-1]+[-nonlinear%q])
            bad=rank(B,q)>rank(A,q)
            name='w4_inconsistent' if bad else 'w4_consistent'
            counts[name]+=1;byshape[(sh,name)]+=1
    homogeneous.cache_clear()
print(json.dumps({'shapes_total':len(shape_list),'counts':dict(counts),'shapes':[{'shape':k[0],'result':k[1],'n':v} for k,v in sorted(byshape.items())]},indent=2))
