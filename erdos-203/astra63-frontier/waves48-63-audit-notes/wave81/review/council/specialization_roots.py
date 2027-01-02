"""Enumerate legal roots at all candidate primes and rank of local M2. Not higher-weight closure."""
import json,sys
from pathlib import Path
import sympy as sp
from importlib.util import spec_from_file_location,module_from_spec
R=Path(__file__).resolve().parent
spec=spec_from_file_location('ind',R.parent/'w56'/'independent.py')
w=module_from_spec(spec);spec.loader.exec_module(w)
m=sp.Symbol('m')
data=json.loads((R/'specialization_trace.json').read_text())
rows=[]
for e in data:
 f=sp.sympify(e['f'])
 for p in e['candidate_proper_primes']:
    q=int(p)
    if not sp.isprime(q):raise ValueError(q)
    g=sp.Poly(f,m,modulus=q)
    if g.is_zero:raise ValueError('zero factor')
    roots=[]
    for h,t in sp.factor_list(g)[1]:
      if h.degree()!=1:continue
      a,b=map(int,h.all_coeffs())
      z=-b*pow(a,-1,q)%q
      if z not in (0,1):roots.append(z)
    for z in roots:
      if g.eval(z)!=0:raise ValueError('not root')
      A=w.mat(tuple(e['shape']),2,z,q)
      r=w.eliminate(A,[0]*len(A),q)[0]
      rows.append({'shape':e['shape'],'q':q,'m':z,'M2_rank':r})
print(json.dumps({'proper_candidate_incidences':sum(len(e['candidate_proper_primes']) for e in data),'legal_root_total':len(rows),'rank_three':sum(r['M2_rank']==3 for r in rows),'rows':rows},indent=2))
