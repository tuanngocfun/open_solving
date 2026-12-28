#!/usr/bin/env python3
import json,contextlib,io,runpy,time
from math import gcd
from itertools import combinations
from sympy import Poly,Symbol,ZZ, factorint
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    h=runpy.run_path(str(Path(__file__).with_name('check_unreduced.py')))
m=Symbol('m'); coef=h['coef']; matrix=h['matrix']; determinant=h['determinant']
data=json.load(open(Path(__file__).with_name('all-k0.json')))
res=[]
for exc in data['exceptions']:
    shape=tuple(exc['shape']); w=exc['w']; fz=exc['f']; mod_factors=factorint(exc['residual'])
    for q in mod_factors:
        q=int(q)
        ff=Poly.from_list(fz,m,modulus=q)
        mat,act=matrix(shape,w)
        g=ff
        for inds in combinations(range(len(mat)),len(act)):
            det=determinant([mat[i] for i in inds])
            if det:g=g.gcd(Poly.from_list(det,m,modulus=q))
            if g.degree()<=0:break
        roots=[]
        if g.degree()>0:
            for p,k in g.factor_list()[1]:
                if p.degree()==1:
                    a,b=map(int,p.all_coeffs()); roots.append((-b*pow(a,-1,q))%q)
        res.append({'shape':shape,'w':w,'q':q,'g':[int(v) for v in g.all_coeffs()],'roots':roots})
print(json.dumps(res))
