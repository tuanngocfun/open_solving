#!/usr/bin/env python3
"""Independent centering theorem check: direct binomial coefficient, Sylvester determinant and trial factorization."""
from itertools import product
from math import comb,gcd,isqrt
import sympy as s
x=s.Symbol('m')
def need(ok,msg):
    if not ok: raise ValueError(msg)
def cf(a,b,c,d):
    need(a+b==c+d,'degrees')
    expr=sum(comb(c,b-j)*comb(d,j)*x**j for j in range(max(0,b-c),min(d,b)+1))
    return s.Poly(expr,x,domain=s.ZZ)
def strip(p):
    for j in (0,1):
        f=s.Poly(x-j,x,domain=s.ZZ)
        while not p.is_zero and p.eval(j)==0:p=p.exquo(f)
    return p
def parts(n):
    if n == 0:raise ValueError("zero")
    n=abs(n);fs=[]
    i=2
    while i*i<=n:
        if n%i==0:
            e=0
            while n%i==0:n//=i;e+=1
            fs.append((i,e))
        i+=1
    if n>1: fs.append((n,1))
    return fs
def sylvester(f,g):
    a,b=list(f.all_coeffs()),list(g.all_coeffs())
    m,n=len(a)-1,len(b)-1
    if m==0:return abs(int(a[0])**n)
    if n==0:return abs(int(b[0])**m)
    A=[[0]*(m+n) for _ in range(m+n)]
    for i in range(n): A[i][i:i+m+1]=a
    for i in range(m): A[n+i][i:i+n+1]=b
    return abs(int(s.Matrix(A).det(method='bareiss')))
def prime(q):
    return q>1 and all(q%i for i in range(2,isqrt(q)+1))
shapes=sorted((a,11,c,d) for a,c,d in product(range(3,12),range(2,19),range(2,19)) if a+9==c+d and c>=d)
need(len(shapes)==61,'shape count')
tot=0; maxima=0; large=0; q_inc=0; common_roots=0; qp=set(); kcontent=set(); detcontent=set()
for a,b,c,d in shapes:
    mx=max(a,b,c,d)
    f=strip(cf(a-1,b-1,c,d))
    g=strip(cf(a-2,b-1,c-1,d)*cf(a-1,b-2,c,d-1)-cf(a-2,b-1,c,d-1)*cf(a-1,b-2,c-1,d))
    cf0,f=f.primitive();cd0,g=g.primitive()
    # Content divides every coefficient, hence only primes in exact content lists matter.
    ks=parts(int(cf0));ds=parts(int(cd0));kcontent|={p for p,e in ks};detcontent|={p for p,e in ds}
    need(all(p<=mx for p,e in ks+ds),(a,b,c,d,ks,ds))
    r=sylvester(f,g);need(r!=0,(a,b,c,d,"zero resultant"))
    # The full resultants are huge but smooth, so prestrip by trial divisors <=100.
    maxima=max(maxima,r.bit_length());large+=int(r.bit_length()>140)
    original=r;small={}
    for p in range(2,101):
        if not prime(p):continue
        if r%p==0:
            e=0
            while r%p==0:r//=p;e+=1
            small[p]=e
    need(r==1,(a,b,c,d,"nontrivial residual",r))
    need(original==__import__('math').prod(p**e for p,e in small.items()),"product")
    for q in sorted(p for p in small if p>mx):
        q_inc+=1;qp.add(q)
        rr=[m for m in range(2,q) if f.eval(m)%q==0 and g.eval(m)%q==0]
        common_roots+=len(rr);need(not rr,(a,b,c,d,q,rr))
    tot+=1
    print(a,b,c,d,"bits",original.bit_length(),"factors",small,"common roots none")
print("PASS",tot,"shapes",large,"large",maxima,"maxbits","q incidences",q_inc,"distinct",sorted(qp),"K0 content primes",sorted(kcontent),"M1 content primes",sorted(detcontent),"proper common roots",common_roots)
