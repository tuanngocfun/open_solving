"""Distinct Prim maximum forest for two large periods."""
from check import *
for d in map(json.loads,(P.parent/'results.jsonl').read_text().splitlines()):
 if d['L'] not in {3603600,3991680}:continue
 rows=dict(d['rows']);core=tuple(tuple(x) for x in d['core']);C={p for p,e in core}
 U=set(rows)-C;V=set(C);weight=F(0)
 while U:
  b=None
  for p in V:
   for q in U:
    if indep(p,rows[p],q,rows[q]):
     z=(F(1,rows[p]*rows[q]),p,q)
     if b is None or z>b:b=z
  if b is None:q=min(U)
  else:
   w,p,q=b;weight+=w
  U.remove(q);V.add(q)
 ck(weight==F(d['attach_gain']),'Prim independent forest optimal sum')
 cv,*_ = core_max(core)
 upper=sum(F(1,e) for e in rows.values())-sum(F(1,e) for p,e in core)+cv-weight
 ck(upper==F(d['upper']),'Prim exact upper')
 print(d['L'],'Prim weight',weight,'upper',upper,'deficit',1-upper,flush=True)
