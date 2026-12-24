from pathlib import Path
from collections import Counter
import json
src=Path(__file__).resolve().parents[2]/'src/w46/W46_S1_census_5m_6m/ff_5m_6m_all.jsonl'
def val(n,q):
 a=0
 while n%q==0:n//=q;a+=1
 return a
def direction(p,e,q):
 # joint exponent e; at least one projected generator has order q.
 u,v=pow(2,e//q,p),pow(3,e//q,p)
 if u==1:
  if v==1:raise ValueError('invalid joint order')
  return 'inf'
 for j in range(q):
  if pow(u,j,p)==v:return str(j)
 raise ValueError('invalid q quotient')
for q in (29,31):
 bins=Counter();res=Counter();maxrows=0
 for l in src.open():
  r=json.loads(l);L=r['L'];a=val(L,q)
  if not a:continue
  rows=[(p,e) for p,e in r['known_rows'] if val(e,q)==a]
  dirs=Counter(direction(p,e,q) for p,e in rows)
  bins[len(dirs)]+=1;maxrows=max(maxrows,len(rows))
  res['residual_top_order_count']+=sum(val(x['e'],q)==a for x in r['residual'])
  res['periods_missing_residual_top']=res['periods_missing_residual_top']+int(not any(val(x['e'],q)==a for x in r['residual']))
 print(q,'periods',sum(bins.values()),'known directions histogram',dict(sorted(bins.items())),'max known active rows',maxrows,'residual records',dict(res))
