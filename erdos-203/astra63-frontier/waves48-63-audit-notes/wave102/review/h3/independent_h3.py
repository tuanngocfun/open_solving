#!/usr/bin/env python3
"""Independent scoped comparison of Wave 102 H3 local algebra; does not enumerate the H3 census."""
import argparse, importlib.util, itertools, json, math, random, sys
from collections import defaultdict
from pathlib import Path
import sympy as S
P = argparse.ArgumentParser()
P.add_argument("input",type=Path)
a=P.parse_args()
spec=importlib.util.spec_from_file_location("h3",a.input/"w102_h3_local_algebra_repaired.py")
h=importlib.util.module_from_spec(spec)
spec.loader.exec_module(h)
rng=random.Random(102203)
primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43]
def fail(msg): raise RuntimeError(msg)
# Independent predicate of support: divisibility by cof4 and all nonexception branch constraints.
num=0
for i in range(8000):
    cof=rng.randrange(-300,301)
    nc=[rng.randrange(-40,41) for _ in range(rng.randrange(5))]
    zc=[rng.randrange(-40,41) for _ in range(rng.randrange(5))]
    ne,ze=rng.randrange(-30,31),rng.randrange(-30,31)
    got=h.union_branches_repaired(cof,nc,zc,ne,ze)
    for p in primes:
        expect=cof%p==0 and ((all(x%p==0 for x in nc) or ne%p==0) or (all(x%p==0 for x in zc) or ze%p==0))
        if (got%p==0)!=expect: fail(("P0-1",cof,nc,zc,ne,ze,p,got,expect))
        num+=1
roots=0
for q in primes:
    for b,c in itertools.product(range(q),repeat=2):
        got=h.projective_roots_repaired(b,c,q)
        pts=[(1,0)]+[(i,1) for i in range(q)]
        expected={ (u,v) for u,v in pts if (b*u*v+c*v*v)%q==0 }
        actual=set(pts if got is None else got)
        if actual!=expected: fail(("P0-2",q,b,c,actual,expected))
        roots+=1
# Explicit polynomial multiply, with all distinct factor terms retained by tags.
def mul(A,B,q):
    C=defaultdict(int)
    for (x,y,e2,e3),v in A.items():
        for (X,Y,E2,E3),w in B.items():
            if e2+E2<=1 and e3+E3<=1:
                key=(x+X,y+Y,e2+E2,e3+E3)
                C[key]=(C[key]+v*w)%q
    return {k:v for k,v in C.items() if v}
def factor(n, x,y,v2,v3,q):
    out={}
    for shift, coeff, tag in [(0,1,(0,0)),(2,v2,(1,0)),(3,v3,(0,1))]:
        if n<shift: continue
        # Expand using repeated elementary polynomial multiplication, not comb(). 
        val={(0,0,0,0):1}
        for _ in range(n-shift):
            val=mul(val,{(1,0,0,0):x,(0,1,0,0):y},q)
        for (i,j,_,_),v in val.items(): out[i,j,*tag]=coeff*v%q
    return out
def direct(A,B,c,d,m,q,v2,v3):
    out={(0,0,0,0):1}
    for n,(x,y),j in zip((A,B,c,d),((1,0),(0,1),(1,1),(1,m)),range(4)):
        out=mul(out,factor(n,x,y,v2[j],v3[j],q),q)
    return [(-out.get((2*A-6+t,2*B-1-t,1,1),0))%q for t in range(6)]
mixed=0
for _ in range(1000):
    c,d = rng.randrange(2,13),rng.randrange(2,13)
    ab=c+d+2
    A=rng.randrange(3,ab-2); B=ab-A
    q=rng.choice(primes)
    m=rng.randrange(q)
    v2=tuple(rng.randrange(q) for _ in range(4))
    v3=tuple(rng.randrange(q) for _ in range(4))
    rep=h.rhs5_convolution_repaired(A,B,c,d,m,q,v2,v3)
    expected=direct(A,B,c,d,m,q,v2,v3)
    if rep!=expected: fail(("P0-3",A,B,c,d,m,q,v2,v3,rep,expected))
    mixed+=1
# Symbolic exact original matrix: K(s,c+d-s,c,d)*m^(-d).
c,d,r,e=S.symbols("c d r eps")
def col(n,j): return S.Matrix([1,n+j*e,n*(n-1)/2+n*j*e+j*(j-1)/2*e**2])
M=S.Matrix.hstack(col(c,d),col(c-2*r,d),col(c,d-2*r))
det=S.factor(M.det())
expected=2*r**2*(2*r+1)*e*(1-e)
if S.expand(det-expected)!=0: fail(("exact determinant",str(det)))
# Original r=1 inhomogeneous A column (s=0,1,2) and normalized Cramer leading term.
def binom_poly(n,j):
    return S.prod(n-i for i in range(j))/S.factorial(j)
v0=lambda n:S.Matrix([1,n,binom_poly(n,2)])
A0=S.Matrix([binom_poly(c,t+2) for t in range(3)])
rhs_num=S.factor(S.Matrix.hstack(v0(c),v0(c-2),-A0).det())
d1=S.factor(rhs_num/6)
if S.expand(d1-binom_poly(c+1,4))!=0: fail(("r=1 inhomogeneous Cramer",str(d1)))
# Test exact normalized original entries with univariate repeated multiplication over small fields.
mat_checks=0
for q in primes[1:]:
    for rr in range(1,8):
        for m in range(1,q):
            cc,dd=2*rr+rng.randrange(0,7),2*rr+rng.randrange(0,7)
            raw=[]
            for nc,nd in [(cc,dd),(cc-2*rr,dd),(cc,dd-2*rr)]:
                p=[1]
                for u in [1]*nc+[m]*nd:
                    pp=[0]*(len(p)+1)
                    for t,v in enumerate(p):
                        pp[t]=(pp[t]+v)%q
                        pp[t+1]=(pp[t+1]+u*v)%q
                    p=pp
                raw.append([p[nc+nd-u]*pow(m,-nd,q)%q for u in range(3)])
            v=raw
            val=(v[0][0]*(v[1][1]*v[2][2]-v[1][2]*v[2][1])-v[1][0]*(v[0][1]*v[2][2]-v[0][2]*v[2][1])+v[2][0]*(v[0][1]*v[1][2]-v[0][2]*v[1][1]))%q
            ee=pow(m,-1,q)
            exp=2*rr*rr*(2*rr+1)*ee*(1-ee)%q
            if val!=exp: fail(("matrix",q,rr,m,cc,dd,val,exp))
            mat_checks+=1
print(json.dumps({"status":"PASS_SCOPED","optimization":sys.flags.optimize,"p0_1_primewise_supports":num,"p0_2_projective_pairs":roots,"p0_3_independent_polynomial_cases":mixed,"full_original_matrix_determinant":str(det),"original_modular_matrix_checks":mat_checks,"r1_inhomogeneous_d1_lead":str(d1)},indent=2))
