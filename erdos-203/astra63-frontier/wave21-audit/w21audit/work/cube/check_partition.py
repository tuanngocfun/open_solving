from pathlib import Path
import json
R=Path(__file__).resolve().parents[3]
p=Path(__file__).parent
def read(f):
 d={}
 for l in f.read_text().splitlines():
  e,k,*ps=map(int,l.split())
  if e in d or k!=len(ps) or k!=len(set(ps)):raise RuntimeError(l)
  d[e]=ps
 return d
a=read(p/'prior_70700_orders.txt');b=read(R/'w17audit/cube_delta_orders.txt')
if set(a)&set(b) or len(a|b)!=83268:raise RuntimeError('union')
c=json.loads(next((R/'w17audit/w17').rglob('cert_cube_universal_225k_complete.json')).read_text())
got={p:e for e,ps in (a|b).items() for p in ps}; expected={int(p):int(e) for p,e in c['verified_primes_40k_225k']}
if got!=expected or sum(len(ps) for ps in (a|b).values())!=len(got): raise RuntimeError('census mismatch')
print('PASS disjoint exact 70700+12568=83268, row census:',len(got))
