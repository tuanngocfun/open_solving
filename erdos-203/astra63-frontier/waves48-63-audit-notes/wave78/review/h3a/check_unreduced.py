#!/usr/bin/env python3
"""Independent unreduced integer-polynomial minors, no quotient reduction or imported M_w construction."""
import importlib.util, json, time, os
from math import comb, gcd
from itertools import combinations, permutations
from pathlib import Path
from sympy import ZZ, Poly, Symbol
from sympy.polys.densearith import dup_add, dup_mul, dup_neg
from sympy.polys.euclidtools import dup_resultant

def require(cond,msg):
    if not cond: raise ValueError(msg)

repo=Path(os.environ.get('ERDOS_REPO_DIR','/tmp/repo_w78'))/'erdos-203/astra63-frontier/waves48-63-audit-notes'
p=repo/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
spec=importlib.util.spec_from_file_location("w65",p)
w65=importlib.util.module_from_spec(spec); spec.loader.exec_module(w65)
def strip(n):
    for p in (2,3,5,7,11,13,17,19):
        while n and n%p==0:n//=p
    return abs(n)

def coef(s,t,u,v):
    if min(s,t,u,v)<0 or s+t!=u+v:return []
    z=[comb(s,v-j)*comb(t,j) if 0<=v-j<=s else 0 for j in range(t,-1,-1)]
    while z and z[0]==0:z.pop(0)
    return z

def matrix(shape,w):
    a,b,c,d=shape; act=[j for j,n in enumerate(shape) if n>=w]; rows=[]
    for u in range(a):
        v=c+d-w-u
        if not 0<=v<b: continue
        # Formal reduction X^a=-e_A X^{a-w}: exactly one leading substitution
        # contributes to weight w; analogous Y reduction.
        row=[dup_neg(coef(c,d,u+w,v),ZZ) if u+w>=a else [],
             dup_neg(coef(c,d,u,v+w),ZZ) if v+w>=b else [],
             coef(c-w,d,u,v),coef(c,d-w,u,v)]
        rows.append([row[j] for j in act])
    return rows,act
def determinant(rows):
    n=len(rows);z=[]
    for perm in permutations(range(n)):
        s=[1]
        for i,j in enumerate(perm):
            s=dup_mul(s,rows[i][j],ZZ)
            if not s:break
        if sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))%2:s=dup_neg(s,ZZ)
        z=dup_add(z,s,ZZ)
    return z

def gcd_intersection(mat,n,f,k0f):
    g=k0f
    for inds in combinations(range(len(mat)),n):
        det=determinant([mat[i] for i in inds])
        if det:g=gcd(g,abs(int(dup_resultant(det,f,ZZ))))
        if strip(g)==1:break
    return strip(g)

t0=time.monotonic_ns()
cases=w65.enumerate_h3_outside_k0()
records=[]
for idx,(shape,f,_) in enumerate(cases,1):
    a,b,c,d=shape;fz=[int(v) for v in f.all_coeffs()]
    kz=coef(c,d,a-1,b-1)
    h=abs(int(dup_resultant(kz,fz,ZZ)))
    for w in range(4,max(shape)+1):
        mat,act=matrix(shape,w)
        g=gcd_intersection(mat,len(act),fz,h)
        records.append([idx,list(shape),w,g])
require(len(records)==440,'wrong count')
require(all(x[-1]==1 for x in records),'nonunit intersection')
print(json.dumps({'status':'PASS','rows':len(cases),'pairs':len(records),'all_stripped_gcd_one':True,'records':records,'elapsed_ms':(time.monotonic_ns()-t0)//1000000},sort_keys=True))
