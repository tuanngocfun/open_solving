import json,math,subprocess,collections,sys,sympy
from functools import lru_cache
from pathlib import Path
src=Path(sys.argv[1]); out=Path(sys.argv[2]); r=json.loads(src.read_text())
def need(c,m):
 if not c: raise ValueError(m)
def stripped(x):
 for p in (2,3):
  while x%p==0:x//=p
 return x
def diffs(A,B):
 return {(a,b):abs(pow(2,max(0,a))*pow(3,max(0,b))-pow(2,max(0,-a))*pow(3,max(0,-b))) for a in range(A) for b in range(-B+1,B) if a>0 or b>0}
d=diffs(31,31); vals=sorted({stripped(x) for x in d.values()})
# Independent factor reconstruction, no producer code.
p=subprocess.run(['factor'],input='\n'.join(map(str,vals))+'\n',text=True,check=True,capture_output=True)
f={}
for l in p.stdout.splitlines():
 x,y=l.split(':'); f[int(x)]=collections.Counter(map(int,y.split()))
need(set(f)==set(vals),'factor census')
proof={}
@lru_cache(None)
def prove(p):
 if p==2:return
 fs=dict(sympy.factorint(p-1))
 need(math.prod(int(q)**int(e) for q,e in fs.items())==p-1,'p-1 product')
 for q in fs:prove(int(q))
 for a in range(2,10000):
  if pow(a,p-1,p)==1 and all(math.gcd(pow(a,(p-1)//int(q),p)-1,p)==1 for q in fs):
   proof[p]={'factors':{int(q):int(e) for q,e in fs.items()},'witness':a};return
 raise ValueError(('No witness',p))
for x,fs in f.items():
 need(math.prod(p**e for p,e in fs.items())==x,('prod',x))
 for p in fs: prove(p)
def logfloor(x,q):
 i=0
 while x>=q:x//=q;i+=1
 return i
stats=[]
for row in r['grids']:
 s=row['side']; ds=diffs(s,s); hits=collections.Counter(p for x in ds.values() for p in f[stripped(x)])
 S=[2**a*3**b for a in range(s) for b in range(s)]
 w={p:max(collections.Counter(x%p for x in S).values()) for p in hits}
 need(all(v>=2 for v in w.values()),'heavy')
 need(all(hits[p]>=2 for p,v in w.items() if v>=3),'3diff')
 def check(k,v):need(row[k]==v,(s,k,row[k],v))
 check('grid_points',s*s);check('canonical_diff_classes',len(ds));check('exact_total_heavy_primes',len(w));check('exact_total_triple_primes',sum(v>=3 for v in w.values()));check('exact_total_heavy_excess',sum(v-1 for v in w.values()));check('q_max_heavy',max(w))
 metrics=[]
 for Q,rr in row['cutoffs'].items():
  Q=int(Q); t={p:v for p,v in w.items() if p>Q}
  e={'exact_H2_count_gt_Q':len(t),'exact_heavy_excess_gt_Q':sum(v-1 for v in t.values()),'exact_max_weight_gt_Q':max(t.values(),default=1),'exact_H3_count_gt_Q':sum(v>=3 for v in t.values()),'exact_2diff_candidate_count_gt_Q':sum(hits[p]>=2 for p in t),'analytic_H2_bound_log_D':sum(logfloor(x,Q) for x in ds.values()),'analytic_H2_bound_log_D_star':sum(logfloor(stripped(x),Q) for x in ds.values())}
  for k,v in e.items():need(rr[k]==v,(s,Q,k,rr[k],v))
  metrics.append({'Q':Q,**e})
 stats.append({'n_label':row['n'],'grid_points':len(S),'heavy':len(w),'triple':sum(v>=3 for v in w.values()),'max_prime':max(w),'metrics':metrics})
 print(s, len(w), len(S),flush=True)
(out/'prime_proofs.json').write_text(json.dumps(proof,sort_keys=True))
(out/'factorizations.json').write_text(json.dumps(f,sort_keys=True))
(out/'result.json').write_text(json.dumps({'status':'PASS','n_unique_diff_values':len(vals),'lucas_proofs':len(proof),'all_grids':stats},indent=2))
