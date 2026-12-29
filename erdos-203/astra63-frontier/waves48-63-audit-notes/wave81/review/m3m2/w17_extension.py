"""Exact char-0 homogeneous normalization t=1 over algebraic closure; W4..W9."""
import sys,json,itertools,os
from pathlib import Path
from sympy import Symbol,Poly,QQ,sympify
from functools import lru_cache
import importlib.util
p=Path(sys.argv[1]);sp=importlib.util.spec_from_file_location("w81",p);w=importlib.util.module_from_spec(sp);sp.loader.exec_module(w)
m=Symbol('m');s=Symbol('s')
Z=w.ZERO_Q;O=w.ONE_Q
def extend(sh,f):
    def add(x,y):
        z=x.copy()
        for k,v in y.items():z[k]=(z.get(k,Z)+v).rem(f)
        return {k:v for k,v in z.items() if not v.is_zero}
    def scale(x,c):return {k:z for k,v in x.items() if not (z:=(v*c).rem(f)).is_zero}
    def mul(x,y):
        out={}
        for i,a in x.items():
            for j,b in y.items():out=add(out,{i+j:(a*b).rem(f)})
        return out
    def neg(x):return scale(x,-O)
    def const(x):return {0:Poly(x,m,domain=QQ).rem(f)}
    def solve(A,B):
        A=[[x.rem(f) for x in r] for r in A];B=B.copy();r=0; piv=[]
        for j in range(len(A[0])):
            i=next((i for i in range(r,len(A)) if not A[i][j].is_zero),None)
            if i is None:continue
            A[r],A[i]=A[i],A[r];B[r],B[i]=B[i],B[r]
            v=A[r][j].invert(f);A[r]=[(x*v).rem(f) for x in A[r]];B[r]=scale(B[r],v)
            for i in range(len(A)):
                if i==r:continue
                v=A[i][j];A[i]=[(x-v*y).rem(f) for x,y in zip(A[i],A[r])];B[i]=add(B[i],scale(B[r],-v))
            piv.append(j);r+=1
        return piv,B[:r],B[r:]
    def rem_s(a,b):
        a=a.copy();d=max(b);inv=b[d].invert(f)
        while a and max(a)>=d:
            i=max(a);v=-(a[i]*inv).rem(f);a=add(a,{i-d+j:(x*v).rem(f) for j,x in b.items()})
        return a
    def gcd(a,b):
        while b:a,b=b,rem_s(a,b)
        if not a:return {}
        return scale(a,a[max(a)].invert(f))
    a,b,c,d=sh
    H=[[const(1),{},const(x)] for x in [-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*d*(d-1)]]
    # v3 actual M3 kernel, respect degree restrictions
    M3=w.mat_poly_clean(sh,3);active=[j for j,n in enumerate(sh) if n>=3];A3=[[r[j] for j in active] for r in M3]
    R,piv=w.rref_poly_mod(A3,f);free=[j for j in range(len(active)) if j not in piv]
    if len(free)>1:raise ValueError('M3 nullity')
    h3=[{} for j in range(4)]
    if free:
        j=free[0];h3[active[j]]={1:O}
        for i,k in enumerate(piv):h3[active[k]]={1:(-R[i][j]).rem(f)}
    for j in range(4):H[j].append(h3[j])
    # gcd of constraints; {} means unconstrained, including if h3 fixed zero
    g={};results=[]
    for k in range(4,18):
        M=w.mat_poly_clean(sh,k);active=[j for j,n in enumerate(sh) if n>=k];A=[[r[j] for j in active] for r in M]
        # A reciprocal coefficient h_k when degree cap exceeded, derived by series inversion
        tails=[{}, {}, {}, {}]
        for j,n_j in ((0,a),(1,b)):
            if n_j>=k:continue
            E=[const(1)]
            for n in range(1,k):
                z={}
                for i in range(1,n+1):z=add(z,mul(H[j][i],E[n-i]))
                E.append(neg(z))
            for i in range(1,k):tails[j]=add(tails[j],mul(H[j][i],E[k-i]))
            tails[j]=neg(tails[j])
        rhs=[]
        for t in range(k+1):
            z=add(scale(tails[0],M[t][0]),scale(tails[1],M[t][1]))
            for ds in itertools.product(range(k),repeat=4):
                if sum(ds)!=k:continue
                p=const(1)
                for j,i in enumerate(ds):p=mul(p,H[j][i])
                if p:z=add(z,scale(p,w.coeff_poly(sh,k,t,ds)))
            rhs.append(neg(z))
        piv,B,C=solve(A,rhs)
        for c in C:g=gcd(g,c)
        def show(poly):return str(sum(x.as_expr()*s**j for j,x in poly.items()))
        results.append({'w':k,'active':len(active),'rank':len(piv),'constraints_gcd':show(g)})
        if g and max(g)==0:return {'shape':sh,'f':str(f.as_expr()),'eliminated_at':k,'weights':results}
        if len(piv)!=len(active):return {'shape':sh,'f':str(f.as_expr()),'stopped_nonunique':k,'weights':results}
        for j in range(4):H[j].append(tails[j])
        for j,v in zip(active,B):H[j][-1]=rem_s(v,g) if g else v
    zvar=Symbol('z')
    polys=[]
    for j,n in enumerate(sh):
        hj=[sum((x.as_expr().subs(m,-1)*s**k for k,x in term.items()),0) for term in H[j][:n+1]]
        if j<2:
            ej=[1]
            for k in range(1,n+1):ej.append(-sum(hj[i]*ej[k-i] for i in range(1,k+1)))
        else:ej=hj
        pp=Poly(sum(ej[k]*zvar**(n-k) for k in range(n+1)),zvar,domain=QQ)
        gg=pp.gcd(pp.diff())
        polys.append({'polynomial':str(pp.as_expr()),'derivative_gcd':str(gg.as_expr())})
    return {'shape':sh,'f':str(f.as_expr()),'weights':results,'set_polynomials':polys}
if __name__=='__main__':
    R=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave80/review/council/resultant_next.json'
    entries=json.loads(R.read_text());out=[]
    for e in entries:
        if e['r2']==3 and e['r']==e['s'] and e['shape']==[8,11,13,4]:
            out.append(extend(tuple(e['shape']),Poly(sympify(e['f']),m,domain=QQ)))
    print(json.dumps(out,indent=2))
