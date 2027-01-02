import json
from pathlib import Path
import sympy as sp
x,y,z=sp.symbols('x y z')
r=json.loads(Path(__file__).with_name('w17_extension.json').read_text())[0]
pa,pb,pc,pd=[sp.sympify(i['polynomial']) for i in r['set_polynomials']]
for p in (pa,pb,pc,pd):
 if sp.gcd(p,sp.diff(p,z))!=1: raise ValueError('not squarefree')
poly=sp.Poly(sp.expand(pc.subs(z,x+y)*pd.subs(z,x-y)),x,y,domain=sp.QQ)
g=sp.groebner([pa.subs(z,x),pb.subs(z,y)],x,y,domain=sp.QQ)
quot,rem=g.reduce(poly.as_expr())
print(json.dumps({'zero_remainder':rem==0,'nonzero_remainder_terms':len(sp.Poly(rem,x,y).terms()) if rem else 0,'squarefree':True,'definition':'P_C(x+y)P_D(x-y) mod (P_A(x),P_B(y))'}))
