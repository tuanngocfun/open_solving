"""Independent pointwise dual verification; rational arithmetic, no scipy."""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path
P=Path(__file__).parent
j=json.loads((P/'constraints.json').read_text()); r=json.loads((P/'replay.json').read_text())
original=P.parents[1]/'w20/W20A-08_joint57_5group_lp/w20a08_joint57_5group_results.json'
orig=json.loads(original.read_text())
states=list(itertools.product(range(7),range(9),range(8),range(4),range(4)))
if [list(s) for s in states]!=j['states']:raise ValueError('state coverage')
B=[F(v) for v in j['b_eq_exact']+j['b_ub_exact']]
specs=[(x,1) for x in j['eq_specs']]+j['ub_specs']
rows=[[sign*math.prod(math.comb(s[k],u) for k,u in enumerate(exps)) for exps,sign in specs] for s in states]
A=list(map(F,j['alpha_exact']))
for row,old in zip(r['table'],orig['table'],strict=True):
 d=F(row['delta'])
 if old['delta']!=row['delta']:raise ValueError('delta mismatch')
 y=list(map(F,row['mu']+row['lam']))
 if len(y)!=139 or any(c<0 for c in y[6:]):raise ValueError('dual sign')
 slack=min(sum((c*v for c,v in zip(y,rr) if c and v),F(0))-max(F(0),(a-d)/(1-d)) for rr,a in zip(rows,A))
 val=sum((c*b for c,b in zip(y,B)),F(0))
 if slack<0 or val!=F(row['cert_lp_unif_exact']):raise ValueError(f'bad dual at {d}')
 total=min(F(1),F(5184,2257)*val+F(r['extra_moments']['m1_extra_aff_tot'])/(1-d))
 if total!=F(row['cert_total_5g_lp_exact']):raise ValueError('total')
 print(d,'minslack',slack,'exact producer match',total==F(old['cert_total_5g_lp_exact']),str(total))
