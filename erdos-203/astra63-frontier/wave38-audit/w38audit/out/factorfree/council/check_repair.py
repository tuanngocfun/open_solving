from pathlib import Path
import json
from fractions import Fraction as F
H=Path(__file__).resolve().parents[2]
r=next(z for z in map(json.loads,(H/'factorfree/pilot_extra.jsonl').read_text().splitlines()) if z['L']==7207200)
t=json.loads((H/'target_core/repair7207200.json').read_text())
def req(x,m):
 if not x:raise RuntimeError(m)
req(dict(r['known_rows'])==dict(t['core']+[v[:2] for v in t['profiles']]),'known pool')
old=F(r['known_upper']);resid=sum(F(z['upper']) for z in r['residual']);new=F(t['known_upper'])
req(old+resid==F(r['upper']) and resid==F(t['residual_upper']),'unchanged residual')
req(new==F(6461,7200) and new+resid==F(803581,858000)==F(t['combined_upper']) and F(t['combined_deficit'])==1-new-resid>0,'repair')
print('PASS same',len(r['known_rows']),'known primes; disjoint residual',len(r['residual']),'buckets; old known',old,'new known',new,'unchanged residual',resid,'combined',new+resid,'deficit',1-new-resid)
