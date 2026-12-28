#!/usr/bin/env python3
"""Check all 61 beta11 m=-1 exceptional slopes; K0(-1) and full-column minor integer gcds."""
from math import gcd
from itertools import combinations
from pathlib import Path
import runpy, contextlib,io,json
from sympy import factorint
with contextlib.redirect_stdout(io.StringIO()): h=runpy.run_path(str(Path(__file__).with_name('check_unreduced.py')))
coef=h['coef'];matrix=h['matrix'];determinant=h['determinant'];strip=h['strip']
def ev(f):
    y=0
    for x in f: y=x-y
    return y
cnt=0; ex=[]
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        t=(a,11,a+9-d,d);k0=ev(coef(t[2],t[3],a-1,10))
        for w in range(4,max(t)+1):
            mat,act=matrix(t,w);g=abs(k0)
            for inds in combinations(range(len(mat)),len(act)):
                det=ev(determinant([mat[i] for i in inds]))
                g=gcd(g,abs(det))
                if strip(g)==1:break
            g=strip(g);cnt+=1
            if g!=1:ex.append({'shape':t,'w':w,'residual':g,'k0':k0})
print(json.dumps({'total':cnt,'exceptions':ex}))
