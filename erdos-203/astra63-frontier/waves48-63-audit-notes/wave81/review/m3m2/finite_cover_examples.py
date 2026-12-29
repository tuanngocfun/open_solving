import json
from pathlib import Path
import sympy as sp
from sympy.polys.galoistools import gf_pow_mod
z=sp.Symbol('z')
r=json.loads(Path(__file__).with_name('w17_extension.json').read_text())[0]
polys=[sp.Poly(sp.sympify(i['polynomial']),z,domain=sp.QQ) for i in r['set_polynomials']]
found=[]
for p in sp.primerange(17,100001):
    if p<=13:continue
    roots=[]
    for pol in polys[::-1]:
        coeff=[int(c.p)*pow(int(c.q),-1,p)%p for c in pol.all_coeffs()]
        if gf_pow_mod([1,0],p,coeff,p,sp.ZZ)!=[1,0]:break
        rr=sp.Poly.from_list(coeff,z,modulus=p).ground_roots()
        if len(rr)!=pol.degree():break
        roots.append(sorted(int(k)%p for k in rr))
    else:
        A,B,C,D=roots[::-1]
        checks=sum((a+b)%p in C or (a-b)%p in D for a in A for b in B)
        if checks!=88:raise ValueError('cover')
        if sum(a*a for a in A)%p==0:raise ValueError('v2 zero')
        found.append({'q':p,'m':p-1,'A':A,'B':B,'C':C,'D':D,'covered_pairs':checks})
        if len(found)>=5:break
print(json.dumps({'cutoff':100000,'examples':found}))
