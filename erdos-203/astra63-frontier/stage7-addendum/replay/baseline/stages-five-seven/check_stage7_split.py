"""Finite diagnostic, not a full covering certificate. Argument: astra63-frontier directory."""
from fractions import Fraction as F
from pathlib import Path
from math import lcm, isqrt
from functools import cache
from itertools import product
import sys
def require(ok):
    if not ok: raise ValueError("invalid certificate")
def factors(n):
    result={}
    for r in range(2,isqrt(n)+1):
        if r*r>n: break
        if n%r: continue
        result[r]=1
        while n%r==0:
            result[r]*=r
            n//=r
    if n>1:result[n]=n
    return result
def order(g,p):
    e=p-1
    for r in factors(e):
        while e%r==0 and pow(g,e//r,p)==1:e//=r
    return e
def row(p):
    e=lcm(order(2,p),order(3,p))
    forms={}
    for r,m in factors(e).items():
        x,y=pow(2,e//m,p),pow(3,e//m,p)
        swap=pow(x,m//r,p)==1
        if swap:x,y=y,x
        require(pow(x,m//r,p)!=1)
        a=next(i for i in range(m) if pow(x,i,p)==y)
        forms[r]=(m,a,swap)
    return forms
def direction(t,r):
    m,a,s=t
    return r if s else a%r
def form(t,x,y):
    m,a,s=t
    return (y+a*x if s else x+a*y)%m
def reduce_forms(A,B,r):
    ts=sorted({v[r] for v in (A,B) if r in v},reverse=True)
    if len(ts)==2 and direction(ts[0],r)==direction(ts[1],r):
        ts.pop()
    return tuple(ts)
anchors=[row(p) for p in (5,7,13,17,19,37)]
@cache
def local(r,ts):
    n={2:16,3:9}[r]
    # Image of the homogeneous retained fibre in the anchor grid.
    tests=[(min(n,m),a,s) for m,a,s in ts]
    H=[(x,y) for x,y in product(range(n),repeat=2) if all(form(t,x,y)==0 for t in tests)]
    counts=[]
    for i,A in enumerate(anchors):
        def vals(P):return [form(P[r],x,y) if r in P else 0 for x,y in H]
        z=vals(A)
        counts.append((len(set(z)),[len(set(zip(z,vals(B)))) for B in anchors[:i]]))
    return counts
@cache
def retained(t2,t3):
    out=F(1)
    u,v=local(2,t2),local(3,t3)
    usable=[i for i,A in enumerate(anchors) if u[i][0]*v[i][0]==A.get(2,(1,))[0]*A.get(3,(1,))[0]]
    for mask in range(1,1<<len(usable)):
        chosen=[i for j,i in enumerate(usable) if mask>>j&1]
        val=sum(F(1,u[i][0]*v[i][0]) for i in chosen)
        val-=sum(F(1,u[i][1][j]*v[i][1][j]) for i in chosen for j in chosen if j<i)
        out=min(out,1-val)
    return out
def main():
    schedule=dict(tuple(map(int,line.split())) for line in (Path(sys.argv[1])/'odd-index-two/schedule.tsv').read_text().splitlines())
    require((schedule[5],schedule[7])==(20,19))
    trigger=row(71)
    require((direction(trigger[5],5),direction(trigger[7],7))==(1,2))
    rows=[]
    for p in range(5,100002,2):
        if p==71 or any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        e=lcm(order(2,p),order(3,p))
        if e>50000 or (p-1)//e>2 or max(factors(e))!=7:continue
        rows.append((p,row(p),(p-1)==2*e and e%2==0))
    require(len(rows)==74)
    total=[F(0)]*7
    for (p,A,I),(u,B,J) in product(rows,repeat=2):
        if not(I or J):continue
        T,U,V=[reduce_forms(A,B,r) for r in (2,3,5)]
        z=F(10000,4*19*81*A[7][0]*B[7][0])
        for m,_,_ in T+U+V:z/=m
        if V:z*=F(5,4)
        b=F(1) if V else F(1,4)
        factor=F(1)
        if len(T)==1:
            if direction(T[0],2)!=1:factor=F(3,4)
            elif len(U)<=1 and all(direction(t,3)!=2 for t in U):factor=F(5,6)
        t=retained(T,U)
        require(0<=t<=factor)
        g=F(7,6)**sum(direction(D[7],7)==2 for D in (A,B))
        c=F(1,5) if len(V)==1 and direction(V[0],5)!=1 else b
        trans=A[7][0]==B[7][0]==7 and direction(A[7],7)!=direction(B[7],7)
        h=F(19,25) if trans else F(1)
        for j,f in enumerate((factor*(1+F(13,36)*b),factor*(1+(g-1)*b),factor*(1+(g-1)*c),t*(1+(g-1)*c),t*(1+F(13,36)*c), t*h*(1+F(13,36)*c),t*(h+(g-h)*c))):
            total[j]+=z*f
    require(int(total[0]*10**15)==21899336344603)
    require(int(total[6]*10**15)==15987345496728)
    require(total[6]<total[5]<total[4]<total[0])
    for name,y in zip(('before','7-aware','5-aware','six-anchor','predecessors-only','conditional-kappa','conditional-split','saving-direction'),total+[total[0]-total[3]]):
        print(name,y,'floor 1e15',int(y*10**15))
if __name__=='__main__':main()
