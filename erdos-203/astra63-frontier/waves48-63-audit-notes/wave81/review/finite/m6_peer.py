"""Independent validation of explicit abstract mass/cofactor multiset."""
from fractions import Fraction
from math import prod
from pathlib import Path
import json,os,sympy
base=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
caps={2:1,42:1,47:1}
for line in (base/'wave77/review/tail/capacity-1024.tsv').read_text().splitlines():
    q,k,c,_=map(int,line.split())
    if q==13 and 59<=k<123:
        caps[k]=c
w={2:1,42:1,60:1,72:1,78:1,82:1,100:1,104:1,123:1382,125:5,126:6,130:11}
if sum(w.values())!=1412 or any(n>caps.get(k,0) for k,n in w.items() if k<123):raise ValueError('caps/cardinality')
f={k:sympy.factorint(k) for k in w}
ps=set().union(*(set(v) for v in f.values()))
rows={}
for p in sorted(ps):
    r=max(v.get(p,0) for v in f.values())
    n=sum(n for k,n in w.items() if f[k].get(p,0)==r)
    if n<p:raise ValueError('cofactor multiplicity')
    rows[int(p)]={'max_power':int(p**r),'count':n}
m=sum(Fraction(n,k) for k,n in w.items())
if m<12:raise ValueError('mass')
print(json.dumps({'K':sum(w.values()),'mass':str(m),'surplus':str(m-12),'rows':rows,'scope':'low capped, unrestricted tail abstract mass/cofactor only','status':'PASS'},sort_keys=True))
