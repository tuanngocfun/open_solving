#!/usr/bin/env python3
"""Second exact derivation of W62 O1 local witness: direct Lagrange sums and polynomial multiplication."""
from itertools import product
from math import prod
q=13;m=2
A=(1,2,11,12);B=tuple(x for x in range(q) if x not in (6,7));C=(0,1,2,6,7,11,12);D=(4,5,6,7,8,9)
a,b,c,d=map(len,(A,B,C,D))
def need(ok,msg):
    if not ok: raise RuntimeError(msg)
def weighted_lagrange(S,j):
    n=len(S)-1+j
    if n<0:return 0
    return sum(pow(r,n,q)*pow(prod((r-s)%q for s in S if s!=r),-1,q) for r in S)%q
def poly(S):
    co=[1]
    for x in S:
        co=[(co[i] if i<len(co) else 0)-(x*co[i-1] if i else 0) for i in range(len(co)+1)]
        co=[v%q for v in co]
    return co
def linpow(n,t):
    p={(0,0):1}
    for _ in range(n):
        r={}
        for (i,j),v in p.items():
            r[i+1,j]=(r.get((i+1,j),0)+v)%q
            r[i,j+1]=(r.get((i,j+1),0)+t*v)%q
        p=r
    return p
def top(c,d):
    z={}
    if min(c,d)<0:return z
    for (i,j),x in linpow(c,1).items():
        for (k,l),y in linpow(d,m).items():
            z[i+k,j+l]=(z.get((i+k,j+l),0)+x*y)%q
    return z
def main():
    PC,PD=map(poly,(C,D))
    n=sum(((x+y)%q in C) or ((x+2*y)%q in D) for x,y in product(A,B))
    need(n==a*b,"cover fails")
    print("covered",n,"/",a*b)
    H=[(weighted_lagrange(A,j),weighted_lagrange(B,j),PC[j] if j<len(PC) else 0,PD[j] if j<len(PD) else 0) for j in range(7)]
    print("H0..6",H)
    w=6;M=[];R=[]
    for t in range(w+1):
        i,j=a-1-w+t,b-1-t
        row=[top(c,d).get((i+w,j),0),top(c,d).get((i,j+w),0),top(c-w,d).get((i,j),0),top(c,d-w).get((i,j),0)]
        rhs=0
        for da,db,dc,dd in product(range(w),repeat=4):
            if da+db+dc+dd==w:rhs-=H[da][0]*H[db][1]*H[dc][2]*H[dd][3]*top(c-dc,d-dd).get((i+da,j+db),0)
        M.append(row);R.append(rhs%q)
    print("matrix and rhs",list(zip(M,R)))
    def fit(u):return all(sum(x*y for x,y in zip(r,u))%q==v for r,v in zip(M,R))
    solutions=[u for u in product(range(q),repeat=4) if fit(u)]
    print("all full W6 solutions",solutions)
    need(solutions==[H[6]] and H[6][0]==7,"counterexample mismatch")
    need(M[1]==[9,0,0,0] and R[1]==11,"isolating row mismatch")
    print("PASS: true local cover with unique W6 solution and forced A6=7, contradicts A6=0 truncation")
if __name__=="__main__":
    main()
