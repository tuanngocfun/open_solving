import json,sys
from pathlib import Path
from fractions import Fraction as F
from math import gcd,isqrt
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'mod3_release/publish/replay/mod144'))
import frontier_base as base
front=root/'w3input/erdos203_wave3_release/census'
H=600000
spf=list(range(H+1))
for q in range(2,isqrt(H)+1):
 if spf[q]==q:
  for e in range(q*q,H+1,q):
   if spf[e]==e: spf[e]=q
powers={5:F(25,24),**base.fl}
assert all(v**7<=q for q,v in powers.items())
def meta(e):
 g=gcd(e,144); m=e
 while m%2==0: m//=2
 while m%3==0: m//=3
 b=0 if m==1 else (1 if g==1 else 2)
 w=F(1,e)
 while m>1:
  q=spf[m]
  w*=base.fl.get(q,F(q*q,q*q-1))
  while m%q==0: m//=q
 return (b,g),w
Elist=(40000,100000,125000)
best={c:{} for c in Elist}
values={}
for e in range(40001,H+1):
 k,w=meta(e)
 values[e]=k,w
 for c in Elist:
  if e>c and w>best[c].get(k,0):best[c][k]=w
from collections import defaultdict
for E,num,nrows in ((100000,17455,3037),(125000,30917,4951)):
 th={k:min(F(9,10)*x,best[E][k]) for k,x in best[40000].items()}
 assert len(th)==22
 assert all((H+1)*x>=1 if not b else g*(H+1)**6*x**7>=1 for (b,g),x in th.items())
 rows=defaultdict(set); primes=set()
 for p,e in json.loads((front/f'extra_allgroups_{E//1000}k.json').read_text()):
  assert type(p)==type(e)==int and 3<p<2**31 and p not in primes
  assert p not in base.rows and p not in base.known_extra
  primes.add(p);rows[e].add(p)
 assert len(primes)==nrows
 es=[e for e,(k,w) in values.items() if w>th[k]]
 assert len(es)==num and rows.keys()<=set(es)
 with (root/f'w3audit/shape{E//1000}.tsv').open('w') as out:
  for e in es: print(e,' '.join(str(x) for x in sorted(rows[e])),file=out)
 print(f'{E}: {len(th)} guard keys, {len(es)} strict flagged orders, {len(primes)} rows listed',flush=True)
