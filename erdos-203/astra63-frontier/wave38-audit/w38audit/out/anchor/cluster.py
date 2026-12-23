from pathlib import Path
import math,json,itertools
from fractions import Fraction as F
from census_hunter import isind,hunter,need
C=Path(__file__).with_name('census.jsonl')
def exact_max(rows):
 n=len(rows); need(n>=1,'nonempty')
 # split disconnected modulus supports, products independent
 comps=[]
 for row in rows:
  e=row[0]; keep=[]; cur=[row]
  for group in comps:
   if any(math.gcd(e,r[0])>1 for r in group):cur+=group
   else:keep.append(group)
  comps=keep+[cur]
 if len(comps)>1:
  cov=1-math.prod(1-exact_max(g)[0] for g in comps)
  return cov,{'components':[exact_max(g)[1] for g in comps]}
 M=math.lcm(*(r[0] for r in rows))
 masks={}
 # using bytearray then int; build per q masks once
 for e,p,a,b in rows:
  bs=[bytearray((M*M+7)//8) for _ in range(e)]
  for k in range(M):
   s=a*k
   for l in range(M):
    z=k*M+l
    bs[(s+b*l)%e][z//8]|=1<<(z%8)
  masks[p]=[int.from_bytes(x,'little') for x in bs]
 # Fix independent highest number of phases via base translation.
 roots=[rows[0]]
 for j in range(1,len(rows)):
  if isind(roots[0],rows[j]):roots.append(rows[j]);break
 # Need translation torus mod M covers all pairs since independent. Others choose all.
 fixed={r[1] for r in roots}
 start=0
 for p in fixed: start|=masks[p][0]
 rest=[r for r in rows if r[1] not in fixed]
 combinations=math.prod(r[0] for r in rest)
 need(combinations<=10000000 and M<=2000,'budget')
 best=0; best_offsets=[]
 for offsets in itertools.product(*(range(r[0]) for r in rest)):
  um=start
  for r,c in zip(rest,offsets):um|=masks[r[1]][c]
  k=um.bit_count()
  if k>best:best=k;best_offsets=list(offsets)
 return F(best,M*M),dict(M=M,p=[r[1] for r in rows],fixed=sorted(fixed),count=combinations,best=best,offsets=best_offsets)
def attach(rows,core):
 # Contract arbitrary precovered core into one root. Prim tree (Kruskal same).
 n=len(rows); pa=list(range(n)); ids=[i for i,r in enumerate(rows) if r[1] in core]
 root=ids[0]
 for i in ids:pa[i]=root
 def rt(i):
  while pa[i]!=i:i=pa[i]
  return i
 edges=[]
 for i,r in enumerate(rows):
  for j,s in enumerate(rows[:i]):
   if isind(r,s):edges.append((F(1,r[0]*s[0]),i,j))
 loss=F(0);chosen=[]
 for v,i,j in sorted(edges,reverse=True):
  a,b=rt(i),rt(j)
  if a!=b:pa[a]=b;loss+=v;chosen.append((rows[i][1],rows[j][1],str(v)))
 return loss,chosen
def main():
 d=[json.loads(l) for l in C.read_text().splitlines() if json.loads(l)['L']==720720][0]; rows=d['census'];raw=F(d['raw'])
 for pp in [(5,7,11,13,19,23),(5,7,11,13,17,19,23),(5,7,13,17,19,23),(5,7,11,13,17,23),(5,7,11,13,19,31,23)]:
  rr=[r for r in rows if r[1] in pp]
  v,meta=exact_max(rr); base=sum(F(1,r[0]) for r in rr)-v
  at,edges=attach(rows,pp)
  print(json.dumps(dict(p=pp,core_max=str(v),core_loss=str(base),attach_loss=str(at),total_loss=str(base+at),deficit=str(1-raw+base+at),meta=meta,attach_edges=edges)),flush=True)
if __name__=='__main__':main()
