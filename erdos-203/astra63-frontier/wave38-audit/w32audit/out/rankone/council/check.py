from itertools import combinations
from fractions import Fraction as F
from random import Random
def cap(q,j,k,delta):
    if k==0: return 1/(1-min(delta,F(j,q)))
    if k<=q:
        u=j*q+k*(q-1-j)+1
    else:
        u=q*q-q+1
    d=min(delta,F(u,q*q))
    return (1-d*F(q,u))/(1-d)
def check(q):
    A=(1<<q)-1
    P=[A<<(q*x) for x in range(1,q)]
    T=[sum(1<<(x*q+(s*x+t)%q) for x in range(q)) for s in range(q) for t in range(q)]
    ds=[F(0),F(3,20),F(1,2),F(4,5),F(9,10),F(99,100)]
    caps={(j,k,d):cap(q,j,k,d) for j in range(q) for k in range(q*q+1) for d in ds}
    r=Random(20261223)
    seq=(range(1<<(len(P)+len(T))) if q==3 else [r.randrange(1<<(len(P)+len(T))) for _ in range(25000)])
    count=0
    lines=P+T
    for s in seq:
        j=(s&((1<<len(P))-1)).bit_count(); k=s.bit_count()-j
        U=0
        for i,L in enumerate(lines):
            if s>>i&1: U|=L
        u=U.bit_count();m=(U&A).bit_count()
        for d in ds:
            if u==0: z=F(1)
            else:
                dd=min(d,F(u,q*q));z=(1-dd*F(q*m,u))/(1-dd)
            if z>caps[j,k,d]:raise RuntimeError((q,j,k,u,m,d,z,caps[j,k,d]))
            count+=1
    for j in range(q):
        U0=0
        for L in P[:j]:U0|=L
        for k in range(1,q+1):
            U=U0
            for i in range(k):U|=T[i*q] # one per slope, all through (0,0)
            u=U.bit_count();m=(U&A).bit_count()
            for d in ds:
                dd=min(d,F(u,q*q));z=(1-dd*F(q*m,u))/(1-dd)
                if z!=caps[j,k,d]:raise RuntimeError(("sharp",q,j,k,d,z,caps[j,k,d]))
    print(q,count,'PASS')
if __name__=='__main__':
    check(3);check(5)
