import json, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
q=29
inp=Path('../../src/w46/W46_S10_q29_crack/w46_s10_q29_results.json')
rows=json.loads(inp.read_text())['still_open_orbits']
def work(row):
 a,b,c,d,m=row['canon'];n=4*q
 ii=[];jj=[];lo=[];hi=[]
 def add(cols,l,h):
  i=len(lo);ii.extend([i]*len(cols));jj.extend(cols);lo.append(l);hi.append(h)
 for g,k in enumerate([a,b,c,d]):add(list(range(g*q,(g+1)*q)),k,k)
 for x in range(q):
  for y in range(q):add([x,q+y,2*q+(x+y)%q,3*q+(x+m*y)%q],1,np.inf)
 # Translate and scale any hypothetical cover: choose 0 and 1 in the complement of first family, 0 in complement of second.
 ub=np.ones(n);ub[0]=ub[1]=ub[q]=0
 r=milp(np.zeros(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),ub),
  constraints=LinearConstraint(coo_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(lo),n)).tocsc(),lo,hi),
  options={'time_limit':2.0,'mip_rel_gap':0.0,'threads':1})
 out={'canon':row['canon'],'solver_status':int(r.status),'message':str(r.message),'witness':None}
 if r.x is not None:
  sets=[sorted(i for i in range(q) if r.x[g*q+i]>.5) for g in range(4)]
  if list(map(len,sets))==[a,b,c,d] and all(x in sets[0] or y in sets[1] or (x+y)%q in sets[2] or (x+m*y)%q in sets[3] for x in range(q) for y in range(q)):
   out['witness']=sets
 return out
if __name__=='__main__':
 with open('milp_results.jsonl','w') as f:
  with ProcessPoolExecutor(max_workers=3) as ex:
   for r in ex.map(work,rows):
    f.write(json.dumps(r)+'\n');f.flush()
    if r['witness']: print('COVER',r['canon'],flush=True)
 print('done')
