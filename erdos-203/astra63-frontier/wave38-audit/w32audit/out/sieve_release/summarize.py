from analytic_interval import *
from pathlib import Path
from batch4 import partners,ELLS
from itertools import combinations
rows=Path(__file__).with_name('rows')
out=[]
for q in (29,31,37,41):
 valid={p:f for p,f in partners(q,10)}
 z=[]
 for path in sorted(rows.glob(f'q{q}_p*.json')):
  r=json.loads(path.read_text());need(r['p'] in valid and r['f']==valid[r['p']])
  need(r['q']==q and len(r['singles'])==4 and len(r['doubles'])==6)
  need({(x['ell'],x['ell2'],x['wheel']) for x in r['singles']}=={(l,1,385) for l in ELLS})
  need({(x['ell'],x['ell2'],x['wheel']) for x in r['doubles']}=={(l,m,5) for l,m in combinations(ELLS,2)})
  for x in r['singles']+r['doubles']:
   need((x['q'],x['p'],x['f'],x['U'])==(q,r['p'],r['f'],400_000_000))
   need(0<=F(x['tail_low'])<=F(x['tail_high']))
  A=F(3*q,20);n=max(fl(A)+1,fl(2*A));C=(n-A)/(q*F(17,20)*(n*(n-1)//2))
  for x in r['singles']+r['doubles']:
   need(x['charge_floor']==fl(S*C*q*q*F(x['tail_low'])))
   need(x['charge_ceil']==ce(S*C*q*q*F(x['tail_high'])))
  need(r['bonferroni_floor']==sum(x['charge_floor'] for x in r['singles'])-sum(x['charge_ceil'] for x in r['doubles']))
  need(r['selected_floor']==max(r['bonferroni_floor'],max(x['charge_floor'] for x in r['singles']),0))
  need(r['baseline_ell13_floor']==next(x['charge_floor'] for x in r['singles'] if x['ell']==13))
  lower=S*C*q*q*(sum(F(x['tail_low']) for x in r['singles'])-sum(F(x['tail_high']) for x in r['doubles']))
  upper=S*C*q*q*(sum(F(x['tail_high']) for x in r['singles'])-sum(F(x['tail_low']) for x in r['doubles']))
  need(fl(lower)==fl(upper),'rounding unresolved')
  need(fl(lower)>=r['bonferroni_floor'])
  # floor of complete Bonferroni sum can improve individual floor/ceil.
  z.append(dict(p=r['p'],f=r['f'],floor=fl(lower),individual_lower=r['selected_floor'],ell13=r['baseline_ell13_floor']))
 out.append(dict(q=q,n=len(z),sum_floor=sum(x['floor'] for x in z),sum_individual=sum(x['individual_lower'] for x in z),sum_ell13=sum(x['ell13'] for x in z),rows=z))
print(json.dumps(out,indent=2));Path(__file__).with_name('summary_exact_floors.json').write_text(json.dumps(out,indent=2))
