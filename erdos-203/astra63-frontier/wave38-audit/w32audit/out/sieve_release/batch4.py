#!/usr/bin/env python3
from analytic_interval import *
from concurrent.futures import ProcessPoolExecutor,as_completed
from itertools import combinations
from pathlib import Path
import argparse
ELLS=(13,17,19,23)
def partners(q,n):
 rows=[]
 for f in range(q,40000,q):
  t=f
  for r in range(2,q+1):
   if prime(r):
    while t%r==0:t//=r
  if t!=1:continue
  for i in branches(val(f,2),val(f,3)):
   p=i*f+1
   if prime(p) and pow(2,f,p)==pow(3,f,p)==1 and all(pow(2,f//r,p)!=1 or pow(3,f//r,p)!=1 for r in range(2,q+1) if prime(r) and f%r==0): rows.append((p,f))
  if len(rows)>=n:return rows[:n]
 raise ValueError('insufficient partners')
def one(x):
 q,p,f=x
 a=[solve(q,p,f,l) for l in ELLS]
 b=[solve(q,p,f,l,l2,5) for l,l2 in combinations(ELLS,2)]
 # lo and hi are rigorous interval bounds on same true kernel. Singles
 # computed on wheel385, double intersections on larger wheel5.
 lc=sum(z['charge_floor'] for z in a)-sum(z['charge_ceil'] for z in b)
 # Can always take best individual trial bound too.
 selected=max(lc,max(z['charge_floor'] for z in a),0)
 return dict(q=q,p=p,f=f,singles=a,doubles=b,bonferroni_floor=lc,selected_floor=selected,baseline_ell13_floor=a[0]['charge_floor'])
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--n',type=int,default=10);ap.add_argument('--workers',type=int,default=3);ap.add_argument('--q',nargs='+',type=int,default=[29,31,37,41])
 args=ap.parse_args();root=Path(__file__).with_name('rows');root.mkdir(exist_ok=True)
 keys=[(q,p,f) for q in args.q for p,f in partners(q,args.n)]
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  jobs={pool.submit(one,k):k for k in keys if not (root/f'q{k[0]}_p{k[1]}.json').exists()}
  for fut in as_completed(jobs):
   r=fut.result(); path=root/f"q{r['q']}_p{r['p']}.json";path.write_text(json.dumps(r,indent=2)); print(r['q'],r['p'],r['bonferroni_floor'],r['selected_floor'],flush=True)
 rows=[json.loads((root/f'q{q}_p{p}.json').read_text()) for q,p,f in keys]
 output={'rows':len(rows),'q_totals':{q:sum(x['selected_floor'] for x in rows if x['q']==q) for q in args.q},'sum_floor':sum(x['selected_floor'] for x in rows),'old_ell13_q29_floor':sum(x['baseline_ell13_floor'] for x in rows if x['q']==29)}
 print(json.dumps(output,indent=2)); Path(__file__).with_name('batch4_summary.json').write_text(json.dumps(output,indent=2))
if __name__=='__main__':main()
