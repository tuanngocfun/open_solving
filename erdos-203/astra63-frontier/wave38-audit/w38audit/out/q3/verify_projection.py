#!/usr/bin/env python3
"""Independent prime/order/gradient, fibres and lattice certificate; stdlib only."""
from itertools import combinations, product
from math import gcd,isqrt,lcm,prod
from collections import Counter
import json
from pathlib import Path

def need(v,msg):
    if not v: raise ValueError(msg)
def fac(n):
    f={}; p=2
    while p*p<=n:
        while n%p==0:f[p]=f.get(p,0)+1;n//=p
        p+=1
    if n>1:f[n]=f.get(n,0)+1
    return f
def isprime(n):return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def order(a,p):
    m=p-1
    for r in fac(m):
        while m%r==0 and pow(a,m//r,p)==1:m//=r
    return m
def primitive(p):
    for g in range(2,p):
        if all(pow(g,(p-1)//r,p)!=1 for r in fac(p-1)):return g
    raise RuntimeError("no primitive root")
def log(a,g,p,e):
    v=1
    for i in range(e):
        if v==a:return i
        v=v*g%p
    raise RuntimeError("not in subgroup")
def det(A):
    M=[r[:] for r in A];n=len(M);den=1;s=1
    for i in range(n-1):
        if M[i][i]==0:
            j=next((j for j in range(i+1,n) if M[j][i]),None)
            if j is None:return 0
            M[i],M[j]=M[j],M[i];s=-s
        pivot=M[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                x=M[j][k]*pivot-M[j][i]*M[i][k]
                need(x%den==0,"nonexact determinant")
                M[j][k]=x//den
        for j in range(i+1,n):M[j][i]=0
        den=pivot
    return s*M[-1][-1]

def projective(a,b,q):
    a%=q;b%=q
    need(a or b,"trivial normal")
    return (1,b*pow(a,-1,q)%q) if a else (0,1)
def cover_test(normals,q):
    n=len(normals)
    allmask=(1<<(q*q))-1
    masks=[[sum(1<<(x*q+y) for x in range(q) for y in range(q) if (a*x+b*y)%q==c) for c in range(q)]+[0] for a,b in normals]
    total=ct=partial=0
    for offsets in product(range(q+1),repeat=n):
        u=0
        for i,c in enumerate(offsets):u|=masks[i][c]
        total+=1
        if u==allmask:
            ct+=1
            if q in offsets:partial+=1
    return total,ct,partial

def main():
    R=Path(__file__).resolve().parent
    dat=json.loads((R/'reconstructed.json').read_text())
    rowset=dat['steps'][0]['old_atoms']
    rows=[]
    for [[p,e]],(p2,d) in zip(rowset,dat['steps'][0]['new_atoms']):
        need(p==p2 and e==3*d and isprime(p),"row validity")
        need(lcm(order(2,p),order(3,p))==e,"joint order")
        g0=primitive(p);g=pow(g0,(p-1)//e,p)
        a,b=log(2,g,p,e),log(3,g,p,e)
        need(pow(g,a,p)==2 and pow(g,b,p)==3 and gcd(gcd(a,b),e)==1,"gradient")
        rows.append(dict(p=p,e=e,d=d,g=g,a=a,b=b,normal=projective(a,b,3)))
    normals=[x['normal'] for x in rows]
    total,ct,partial=cover_test(normals,3)
    need((total,ct,partial)==(1024,36,0),"mandatory offset enumeration")
    ds=[x['d'] for x in rows];n=len(rows)
    mat=[[x['a'],x['b']]+[x['d'] if i==j else 0 for j in range(n)] for i,x in enumerate(rows)]
    dminor=0
    for ix in combinations(range(n+2),n):
        dminor=gcd(dminor,det([[row[i] for i in ix] for row in mat]))
    idx=prod(ds)//dminor
    # Diagonal candidate can be verified directly, no hidden external HNF.
    h=(1530900,1224720)
    need(all((x['a']*h[0])%x['d']==0 and (x['b']*h[1])%x['d']==0 for x in rows),"candidate HNF vectors not in kernel")
    need(prod(h)==idx==1874923848000,"index mismatch")
    print(json.dumps(dict(rows=rows,normal_counts=dict((str(k),v) for k,v in Counter(normals).items()),fiber_offset_patterns=total,full=ct,full_with_absent=partial,lcm=lcm(*ds),product_moduli=prod(ds),gcd_maximal_minors=dminor,index=idx,HNF=[[h[0],0],[0,h[1]]],SNF=[gcd(*h),lcm(*h)],density_improvement=idx//lcm(*ds)),indent=2))
if __name__=='__main__':main()
