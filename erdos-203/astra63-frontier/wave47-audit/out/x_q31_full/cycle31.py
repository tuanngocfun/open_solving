import json,random,itertools as I
from pathlib import Path
import full31 as F
p=Path(__file__).resolve().parent
data=json.loads((p/'census.json').read_text())
rng=random.Random(431)
Q=31
def trycycle(c,d,s1,s2,ntrial=2000):
    if (c*s1+d*s2)%Q:return None
    L=[s1]*c+[s2]*d
    for _ in range(ntrial):
        rng.shuffle(L);seen=set();x=0;C=[];D=[]
        for st in L:
            if x in seen:break
            seen.add(x);(C if st==s1 else D).append(x);x=(x+st)%Q
        else:return C,D,seen
    return None
def find(can):
    for a,b,c,d,m in F.orbit(can):
        if Q-a!=2:continue
        s1,s2=-1%Q,-pow(m,-1,Q)%Q
        T=trycycle(c,d,s1,s2)
        if T is not None:
            C,E,B=T
            yield a,b,c,d,m,C,E,B
        for i,j in I.product(range(1,c),range(1,d)):
            if (i*s1+j*s2)%Q:continue
            T=trycycle(i,j,s1,s2,60);U=trycycle(c-i,d-j,s1,s2,60)
            if T is None or U is None:continue
            C,E,B=T;Cc,Ee,Bb=U
            for t in range(1,Q):
                Bt={(x+t)%Q for x in Bb}
                if B&Bt:continue
                yield a,b,c,d,m,C+[(x+t)%Q for x in Cc],E+[(x+t)%Q for x in Ee], B|Bt
def check(can,w):
    a,b,c,d,m,C,E,B=w
    Ac=set(range(Q))-{0,1};Bc=set(range(Q))-B;D={m*x%Q for x in E};C=set(C)
    if F.canon(tuple(map(len,(Ac,Bc,C,D)))+(m,))!=can:return
    if len(Ac)+len(Bc)+len(C)+len(D)!=60:return
    if not all(x in Ac or y in Bc or (x+y)%Q in C or (x+m*y)%Q in D for x,y in I.product(range(Q),repeat=2)):return
    return {'canon':can,'m':m,'A_c':sorted(Ac),'B_c':sorted(Bc),'C':sorted(C),'D':sorted(D)}
W=[]
for can in map(tuple,data['selected']):
    if min(Q-can[0],Q-can[1],can[2],can[3])!=2:continue
    for w in find(can):
        z=check(can,w)
        if z:
            W.append(z);break
(p/'cycle_witnesses.json').write_text(json.dumps(W,indent=2))
print('exact direct verified cycles',len(W))
