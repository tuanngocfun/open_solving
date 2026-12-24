import json
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import gcd
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
def need(condition, message):
 if not condition: raise ValueError(message)
for w,folder,tsv,rows in [(43,'direction1_3m','s1_exact_s_known_2m_3m_ge95.tsv','s1_ff_2m_3m_ge95.jsonl'),(44,'direction1_4m','s1_exact_s_known_3m_4m_ge95.tsv','s1_ff_3m_4m_all1136.jsonl')]:
 p=ROOT/'src'/f'w{w}'/folder
 calc={int(l.split()[0]):l.split()[1] for l in (OUT/f'independent-w{w}-targets.txt').read_text().splitlines()}
 ts={int(l.split()[0]):F(l.split()[1]) for l in (p/tsv).read_text().splitlines()}
 data=[json.loads(l) for l in (p/rows).read_text().splitlines()]
 need(set(calc)==set(ts)=={r['L'] for r in data} and len(data)==len(ts), f'w{w} target set')
 need(all(('100' if v>=1 else '95')==calc[k] for k,v in ts.items()),'threshold label')
 for r in data:
  k=r['L']; u=F(r['upper']); ku=F(r['known_upper'])
  need(u<1 and 1-u==F(r['deficit']) and r['excluded'] is True, f'invalid exclusion {k}')
  need(sum(F(1,e) for p,e in r['known_rows'])>=ku and sum(F(1,e) for p,e in r['known_rows'])<=ts[k],f'known rows {k}')
  need(ku+sum(F(x['upper']) for x in r['residual'])==u,f'residual sum {k}')
  need(len({e['e'] for e in r['residual']})==len(r['residual'])==r['residual_orders'],f'unique residual order {k}')
 print('W',w,'records',len(data),'exact target labels',dict(Counter(calc.values())),'max',max((F(r['upper']),r['L']) for r in data))
q=29; n=0
for r1 in range(1,(q-1)//2+1):
 for r2 in range(1,(q-1)//2+1):
  A=set(range(2*r1));B=set(range(2*r2));C={2*j+1 for j in range(r1+r2-1)};D={2*j for j in range(-(r2-1),r1)}
  C={x%q for x in C};D={x%q for x in D}
  need(len(C)==len(D)==r1+r2-1,'bad cardinality')
  need(all(x not in A or y not in B or (x+y)%q in C or (x-y)%q in D for x in range(q) for y in range(q)),f'cover fails r1,r2={r1,r2}')
  n+=1
print('q29 all ordered parity rectangles covered',n)
