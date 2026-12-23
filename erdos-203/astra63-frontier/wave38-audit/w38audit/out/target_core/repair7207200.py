from replay import *
base=next(json.loads(s) for s in (OUT/'factorfree/pilot_extra.jsonl').read_text().splitlines() if json.loads(s)['L']==7207200)
rr=[tuple(r) for r in base['known_rows']]
core=tuple(r for r in rr if r[0] in (5,7,11,13,19,23))
z=upper(rr,core)
r=F(base['upper'])-F(base['known_upper'])
u=F(z['upper'])+r
z.update(L=7207200,known_upper=z['upper'],residual_upper=str(r),combined_upper=str(u),combined_deficit=str(1-u),source='pilot_extra.jsonl')
print(json.dumps(z),flush=True)
