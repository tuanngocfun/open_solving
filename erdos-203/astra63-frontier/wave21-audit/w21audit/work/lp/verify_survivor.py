"""Exact consumer replay of every coupled LP certificate, no SciPy needed."""
import json,itertools,math
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).parent
j=json.loads((p/'constraints.json').read_text()); c=json.loads((p/'conditional_moments.json').read_text());z=json.loads((p/'survivor_lp_replay.json').read_text())
eta=F(2257,5184)
if F(z['eta'])!=eta:raise ValueError('bad eta')
extra=F(json.loads((p/'extra_safe.json').read_text())['safe_aff'])
states=list(itertools.product(*(range(n) for n in (7,9,8,4,4))))
if j['states']!=[list(t) for t in states] or len(states)!=z['nstates']:raise ValueError('state coverage')
U=[(a,1) for a in j['eq_specs']]+j['ub_specs']
B=[eta]+list(map(F,j['b_eq_exact']+j['b_ub_exact']))+[eta*F(x) for x in c['B']]
if B!=list(map(F,z['B'])): raise ValueError('b mismatch')
for r in z['table']:
 d=F(r['delta']);y=list(map(F,r['dual']))
 if len(y)!=len(B) or any(a<0 for a in y[z['E']:]):raise ValueError('bad signs')
 low=None
 for i,st in enumerate(states):
  def m(exps):return math.prod(math.comb(x,k) for x,k in zip(st,exps))
  both=sum((v*sign*m(spec) for v,(spec,sign) in zip(y[1:],U) if v),F(0))
  live=y[0]+both+sum((v*m(spec) for v,spec in zip(y[1+len(U):],c['specs']) if v),F(0))
  live-=max(F(0),(F(j['alpha_exact'][i])-d)/(1-d))/eta
  slack=min(both,live)
  low=slack if low is None else min(low,slack)
 if low<0:raise ValueError('negative slack')
 val=sum((f*g for f,g in zip(y,B)),F(0))
 total=min(F(1),val+extra/(1-d))
 if val!=F(r['raw']) or total!=F(r['total']):raise ValueError('bound mismatch')
 print(d,'PASS',2*len(states),'min_slack',low,'bound',total,float(total),flush=True)
