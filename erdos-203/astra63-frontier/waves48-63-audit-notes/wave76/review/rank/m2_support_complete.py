#!/usr/bin/env python3
"""Necessary M2 nullity>=2 support for proper q and m not 0,1,-1.
Also tests all rational common roots against exact full polynomial minors.
No global inference or higher-weight completeness claimed."""
import ast,re,sys
from pathlib import Path
from itertools import combinations
from math import comb,gcd,prod,isqrt
import sympy as s
x=s.Symbol('m')
P=lambda a:s.Poly(a,x,domain=s.ZZ)
def need(c,msg):
    if not c:raise ValueError(msg)
def cf(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:return P(0)
    return P(sum(comb(c,v-j)*comb(d,j)*x**j for j in range(max(0,v-c),min(d,v)+1)))
def strip(p):
    if p.is_zero:return p
    for z in (0,1,-1):
        f=P(x-z)
        while p.eval(z)==0:p=p.exquo(f)
    return p
def prime(q):
    if q<2:return False
    if q in (2,3):return True
    if q%2==0 or q%3==0:return False
    return all(q%i and q%(i+2) for i in range(5,isqrt(q)+1,6))
def norm(p,q):
    return s.Poly(p.as_expr(),x,modulus=q)
def roots(p,q):
    if p.is_zero: raise ValueError("all-m exceptional")
    if p.degree()<=0:return []
    # finite rational roots only, using modular repeated squaring
    xx=s.Poly(x,x,modulus=q); rr=s.Poly(1,x,modulus=q); zz=xx.rem(p)
    n=q
    while n:
        if n%2:rr=(rr*zz).rem(p)
        zz=(zz*zz).rem(p);n//=2
    h=s.gcd(p,rr-xx)
    if h.degree()==0:return []
    fs=s.factor_list(h)[1]
    need(all(f.degree()==1 for f,e in fs),"nonlinear root factor")
    return sorted({(-int(f.eval(0))*pow(int(f.LC())%q,-1,q))%q for f,e in fs})
shapes=[(a,11,a+9-d,d) for a in range(3,12) for d in range(2,(a+9)//2+1)]
pcs=set();cases=set();qinc=0
for a,b,c,d in shapes:
    t=(a,b,c,d);mx=max(t)
    KK=cf(a-1,b-1,c,d);K=strip(KK)
    M=[]
    for t0 in range(3):
        u=a-3+t0;v=b-1-t0
        M.append([-cf(u+2,v,c,d) if u+2>=a else P(0),-cf(u,v+2,c,d) if v+2>=b else P(0),cf(u,v,c-2,d),cf(u,v,c,d-2)])
    raw=[P(s.Matrix([[M[i][j].as_expr() for j in cols] for i in range(3)]).det()) for cols in combinations(range(4),3)]
    minors=[strip(f) for f in raw]
    G=K
    for f in minors:G=s.gcd(G,f)
    need(G.degree()==0,(t,"remaining generic polynomial",G))
    R=gcd(*(abs(int(s.resultant(K,f,x))) for f in minors if not f.is_zero))
    need(R>0,(t,"no finite resultants"))
    residual=R;fs={}
    for p in s.primerange(2,102):
        p=int(p)
        if residual%p==0:
            e=0
            while residual%p==0:residual//=p;e+=1
            fs[p]=e
    ff={int(p):int(e) for p,e in s.factorint(residual).items()}
    fs.update(ff);need(prod(p**e for p,e in fs.items())==R,(t,"factor product"))
    for q in fs:
        if q not in pcs:need(prime(q),("factor composite",q));pcs.add(q)
    out=[]
    for q in sorted(p for p in fs if p>mx):
        qinc+=1
        Gq=norm(K,q)
        for f in minors:Gq=s.gcd(Gq,norm(f,q))
        for m in roots(Gq,q):
            if m in (0,1,q-1):continue
            need(KK.eval(m)%q==0 and all(f.eval(m)%q==0 for f in raw),(t,q,m,"spurious root"))
            cases.add((t,q,m));out.append((q,m))
    print(t,"resultant bits",R.bit_length(),"q>max roots",out,flush=True)
need(len(shapes)==61,"shape count")
print("PASS FINITE SUPPORT",len(shapes),"shapes",len(pcs),"primes",qinc,"proper incidences",len(cases),"proper rank-drop keys")
m2log=Path(sys.argv[1])
old=set()
for line in m2log.read_text().splitlines():
    mo=re.search(r"\[NEW>187\] M_2 (\([^)]*\)).* q=(\d+) roots=\[[^]]*\] K0_zero=(\[[^]]*\])",line)
    if mo:
        for m in ast.literal_eval(mo[3]):old.add((ast.literal_eval(mo[1]),int(mo[2]),m))
print("OLD",len(old),"covered",len(old&cases),"missing",sorted(old-cases),"additional",len(cases-old))
print("ALL_EXTRA",sorted(cases-old))
