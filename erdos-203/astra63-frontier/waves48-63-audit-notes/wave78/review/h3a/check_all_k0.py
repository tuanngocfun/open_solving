#!/usr/bin/env python3
"""Expand Subbranch B: ALL K0 factors, not just H3 outside factors. No factorization of huge residuals."""
import json,time,runpy,contextlib,io
from math import gcd
from itertools import combinations
from sympy import ZZ, Poly, Symbol,factor_list
from sympy.polys.euclidtools import dup_resultant
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    h=runpy.run_path(str(Path(__file__).with_name('check_unreduced.py')))
coef=h['coef']; matrix=h['matrix']; determinant=h['determinant']; strip=h['strip']
m=Symbol('m')
t0=time.monotonic_ns()
counts={'unit':0,'generic':0,'nonunit':0,'total':0}
exceptions=[]
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        shape=(a,11,a+9-d,d)
        kz=coef(shape[2],d,a-1,10)
        fzlist=factor_list(Poly.from_list(kz,m,domain=ZZ))[1]
        for f,k in fzlist:
            fz=[int(x) for x in f.all_coeffs()]
            if f.degree()==1 and any(f.eval(x)==0 for x in (0,1,-1)):continue
            for w in range(4,max(shape)+1):
                mat,act=matrix(shape,w)
                g=0
                for inds in combinations(range(len(mat)),len(act)):
                    det=determinant([mat[i] for i in inds])
                    if det:g=gcd(g,abs(int(dup_resultant(det,fz,ZZ))))
                    if strip(g)==1:break
                g=strip(g)
                counts['total']+=1
                key='unit' if g==1 else 'generic' if g==0 else 'nonunit'
                counts[key]+=1
                if key!='unit':exceptions.append({'shape':shape,'f':fz,'w':w,'status':key,'residual':g})
print(json.dumps({'counts':counts,'exceptions':exceptions,'elapsed_ms':(time.monotonic_ns()-t0)//1000000}))
