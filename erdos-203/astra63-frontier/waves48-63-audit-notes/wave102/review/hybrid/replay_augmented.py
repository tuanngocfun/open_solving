"""Recomputed augmented bounds for inferred (not originally supplied) q<=50000 pools."""
import sys,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from replay_hybrid import S,tables,upper
def worker(x):
 r,q,ext=x
 P=r['pool']+ext
 c=[5,7,11,13]
 t=tables(S,P)
 b=upper(t,c,P,False)
 return dict(L=r['L'],threshold=q['threshold'],k=len(ext),external_primes=ext,computed_B=b['B'],computed_states=b['states'],claimed_B=q['claimed_B'],same=b['B']==q['claimed_B'])
def main():
 base,weights,stock,out=map(Path,sys.argv[1:])
 base={r['L']:r for r in json.loads(base.read_text())['rows']}
 stock={r['L']:r for r in json.loads(stock.read_text())['periods']}
 rows=json.loads(weights.read_text())['rows']
 tasks=[]
 for q in rows:
  if q['threshold'] not in ('500','1000'):continue
  r=base[q['L']]
  q['claimed_B']=stock[q['L']]['out_of_pool_K_max'][q['threshold']]['verification']['exact_B_C_augmented']
  tasks.append((r,q,q['claimed_K_actual_q']))
 got=[]
 with ProcessPoolExecutor(max_workers=2) as ex:
  for r in ex.map(worker,tasks):
   got.append(r)
   print({k:v for k,v in r.items() if k!='external_primes'},flush=True)
   out.write_text(json.dumps({'rows':got},indent=2))
if __name__=='__main__':main()
