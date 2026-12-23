"""Build and check exact named exclusion registry, not a replacement theorem verifier."""
from pathlib import Path
from math import gcd,isqrt
from fractions import Fraction as F
import csv,json,hashlib
HERE=Path(__file__).resolve().parent; OUT=HERE.parent
def need(c,m):
 if not c:raise RuntimeError(m)
def read(path):
 return [json.loads(t) for t in path.read_text().splitlines() if t.startswith('{')]
def prime(p):
 if p<2:return False
 if p%2==0:return p==2
 return all(p%d for d in range(3,isqrt(p)+1,2))
def divprime(e):
 q=2
 v=[]
 while q*q<=e:
  if e%q==0:
   v.append(q)
   while e%q==0:e//=q
  q+=1
 if e>1:v.append(e)
 return v
def density_verify(d):
 L=d['L'];rem=gcd((1<<L)-1,pow(3,L)-1);need(hex(rem)==d['gcd_hex'],'GCD')
 seen=set()
 for p,e in d['rows']:
  need(p>3 and prime(p) and p not in seen and L%e==0 and rem%p==0,'prime/row')
  seen.add(p);need(pow(2,e,p)==pow(3,e,p)==1,'joint order')
  need(all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in divprime(e)),'minimality')
  while rem%p==0:rem//=p
 need(rem==1 and len(seen)==d['n'],'complete census')
 u=sum((F(1,e) for p,e in d['rows']),F(0));need(u==F(d['upper']) and 1-u==F(d['deficit']) and u<1,'density')
 return u
def main():
 entries={}; counts={}
 def add(L,u,method,source,proof,kind):
  need(isinstance(L,int) and L>0 and L not in entries,'duplicate period')
  need(0<=u<1,'coverage upper must be <1')
  counts[method]=counts.get(method,0)+1
  entries[L]=dict(L=L,method=method,upper=str(u),deficit=str(1-u),scope='all-index finite pure; period divides L',margin_type=kind,source=str(source.relative_to(OUT)),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),proof=proof)
 s=OUT/'fibre/replay.jsonl'
 for d in read(s):
  L=d['L'];need(d['excluded'] is True and d['augment'],'fibre record')
  add(L,F(L*L-1,L*L),'coupled-fibre',s,'fibre/council/REVIEW.md','torus granularity after noncoverage')
 s=OUT/'gcd/replay.jsonl'
 for d in read(s):
  if 'L' not in d:continue
  L=d['L'];need(d['remaining']==[] and d['steps'],'GCD peel record')
  add(L,F(L*L-1,L*L),'maximal-depth peel',s,'gcd/council/REVIEW.md','torus granularity after noncoverage')
 s=HERE/'density.jsonl'
 for d in read(s):
  add(d['L'],density_verify(d),'density',s,'registry/density.py; registry/verify_registry.py','direct rational bound')
 s=OUT/'overlap/hunter.log'
 for d in read(s):
  need(d['excluded'] is True,'Hunter record')
  add(d['L'],F(d['extended_upper']),'core/Hunter',s,'overlap/council/REVIEW.md','direct rational bound')
 for name in ['pilot1000.jsonl','pilot_extra.jsonl']:
  s=OUT/'factorfree'/name
  for d in read(s):
   if d['L']==7207200:
    need(d['excluded'] is False,'expected HOLD before repair')
    t=OUT/'target_core/repair7207200.json';r=json.loads(t.read_text())
    res=sum((F(v['upper']) for v in d['residual']),F(0))
    need(len(d['known_rows'])==54 and res==F(r['residual_upper']) and F(r['known_upper'])+res==F(r['combined_upper']),'repair arithmetic')
    add(d['L'],F(r['combined_upper']),'factor-free + target-core',t,'factorfree/council/REVIEW.md; target_core/PROOF.md','direct rational bound')
   else:
    need(d['excluded'] is True and F(d['upper'])+F(d['deficit'])==1,'factorfree record')
    add(d['L'],F(d['upper']),'factor-free',s,'factorfree/PROOF.md; factorfree/council/REVIEW.md','direct rational bound')
 need(len(entries)==57,'count')
 need(counts=={'coupled-fibre':6,'maximal-depth peel':3,'density':3,'core/Hunter':10,'factor-free':34,'factor-free + target-core':1},'category count')
 rows=[entries[L] for L in sorted(entries)]
 payload=dict(scope='Explicitly listed periods only, not every L in an interval. Inherited proof audits remain attached. No Erdős #203 solution.',count=len(rows),categories=counts,rows=rows)
 (HERE/'registry.json').write_text(json.dumps(payload,indent=2)+'\n')
 with (HERE/'registry.csv').open('w') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
 print(json.dumps(dict(total=len(rows),counts=counts,largest=max(entries),density=[entries[L] for L in (144144,648648,840840)]),indent=2))
if __name__=='__main__':main()
