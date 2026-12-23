from fractions import Fraction as F
from pathlib import Path
import json
import solve_core as c
H=Path(__file__).resolve().parent
eq,ub,_,alpha,details,gg=c.build()
S=10**24
r=json.loads((H/'residual.json').read_text())
if (r['residual_count'], r['m2_upper_S'])!=(877,15672479576225692903782):raise ValueError('residual data mismatch')
m1=F(44629616321601498109725,S);m2=F(r['m2_upper_S'],S)
delta=c.DELTA
def costs(l):
 return tuple(max(F(0),a-l*delta)/(1-delta)/c.ETA for a in alpha)+(F(0),)*32
def result(l,dual):
 cst=costs(l);val,slack=c.objective(eq,ub,cst,dual)
 t=(1-l)*delta
 v=min(m1/m2,F(1,2)/t) if t else F(0)
 res=(t*v*v*m2+(1-2*t*v)*m1)/(1-delta)
 total=val+res
 ceil=lambda x:-(-(x.numerator*S)//x.denominator)
 return dict(lambda_=str(l),core_exact=str(val),core_S=ceil(val),residual_exact=str(res),residual_S=ceil(res),total_exact=str(total),total_S=ceil(val)+ceil(res),saving_S=52950476108273832068330-ceil(val)-ceil(res),min_slack=str(min(slack)),dual=list(map(str,dual)),m1_S=44629616321601498109725,m2_S=r['m2_upper_S'],alpha=list(map(str,alpha)),moments=details)
if __name__=='__main__':
 import sys
 if '--solve' in sys.argv:
  best=None
  for i in range(101):
   l=F(i,100);z=result(l,c.discover(eq,ub,costs(l)))
   if best is None or z['total_S']<best['total_S']:best=z
  (H/'best_certificate.json').write_text(json.dumps(best,indent=2))
 else:
  prev=json.loads((H/'best_certificate.json').read_text())
  best=result(F(prev['lambda_']),list(map(F,prev['dual'])))
  if best!=prev:raise RuntimeError("exact certificate data mismatch")
 print(json.dumps({k:v for k,v in best.items() if k not in ('dual','alpha','moments')},indent=2))
