"""The mixed100k exception set is an exact subset of the allgroups100k set."""
import json
from pathlib import Path
from fractions import Fraction
root=Path(__file__).resolve().parent.parent
d=root/'w3input/erdos203_wave3_release/census'
a=json.loads((d/'census_mixed100k.json').read_text())
all_rows={tuple(r) for r in json.loads((d/'extra_allgroups_100k.json').read_text())}
mixed={tuple(r) for r in a['extra']}
orders={e for e,b,g in a['orders']}
t={ (b,g): Fraction(n,d) for b,g,n,d in a['thresholds'] }
assert len(orders)==13140 and len(mixed)==2728 and len(t)==22
assert mixed=={(p,e) for p,e in all_rows if e in orders}
got=[]
with (root/'w3audit/shape100.tsv').open() as f:
 for line in f:
  e,*_=map(int,line.split());got.append(e)
assert orders<=set(got)
print('subset/equality of listed rows PASS: 13140 shapes, 2728 rows (conditional on exact shape classification and allgroups residual)')
import sys
sys.path.insert(0,str(root/'mod3_release/publish/replay/mod144'))
import frontier_base as b
cert=lambda n:json.loads((d.parent/f'certificates/cert_cube_{n}.json').read_text())
def coeff(a):return {(x['group'],x['g']):Fraction(int(x['num']),int(x['den'])) for x in a['thresholds']}
t100=coeff(cert(5091))
told=coeff(cert(3776))
assert t=={k:t100[k] if k[0]==2 else told[k] for k in t}
assert all(t[k]>=t100[k] for k in t)
reconstructed=set()
def weight(e,parts):
 v=Fraction(1,e)
 for q in parts:
  if q>=5:v*=b.fl.get(q,Fraction(q*q,q*q-1))
 return v
from math import gcd
for e in got:
 parts=b.fac(e);g=gcd(e,144)
 j=0 if max(parts)<5 else 1 if g==1 else 2
 if weight(e,parts)>t[j,g]: reconstructed.add((e,j,g))
assert reconstructed=={tuple(row) for row in a['orders']}
print('exact mixed100k exception flags and 22 threshold ordering PASS')
