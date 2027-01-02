from pathlib import Path
import json,itertools
from fractions import Fraction as F
base=Path('/tmp/w107v2/input/track6_mod36_cap60000')
orig=json.loads((base/'opt_cap60000_freshlp_mod36.json').read_text())
mut=json.loads(Path('/tmp/w107v2/review/cap/mutant_nontriangular.json').read_text())
pool=dict(tuple(map(int,l.split())) for l in (base/'order60000_pool.txt').read_text().splitlines())
def check(c):
  larger=[]; badvaluation=[]; directions=[]
  for q0,ps in c['anchors'].items():
    q=int(q0); sigs=[]
    for p in ps:
      e=pool[p]
      if e%q!=0 or e%(q*q)==0: badvaluation.append((p,e,q))
      n=e
      for r in range(2,q+1):
        while n%r==0:n//=r
      if n!=1:larger.append((p,e,q,n))
      a,b=pow(2,e//q,p),pow(3,e//q,p)
      sig=tuple((x,y) for x in range(q) for y in range(q) if pow(a,x,p)*pow(b,y,p)%p==1)
      if len(sig)!=q:raise ValueError('projection')
      sigs.append(sig)
    if len(set(sigs))!=len(sigs):directions.append(q)
  return dict(anchors=sum(map(len,c['anchors'].values())),coordinate_count=len(c['anchors']),larger=larger,badvaluation=badvaluation,duplicate_directions=directions)
print(check(orig))
print(check(mut))
# independent finite oracle for the pointwise conditioning factors.
q=5
pts=tuple(itertools.product(range(q),repeat=2))
lines=[[sum(1<<i for i,(x,y) in enumerate(pts) if (y-m*x)%q==a) for a in range(q)] for m in range(q)]
lines+=[[sum(1<<i for i,(x,y) in enumerate(pts) if x==a) for a in range(q)]]
full=(1<<(q*q))-1
count=0
for k in range(1,q):
  for ds in itertools.combinations(range(q+1),k):
    for offsets in itertools.product(range(q),repeat=k):
      removed=0
      for d,a in zip(ds,offsets):removed|=lines[d][a]
      remaining=full^removed
      if remaining.bit_count() < (q-1)*(q-k+1): raise ValueError('wrong complement bound')
      for j,group in enumerate(lines):
        for line in group:
          ratio=F(q*(line&remaining).bit_count(),remaining.bit_count())
          bound=F(q,q-k+1) if k>1 else F(q,q-1) if j==ds[0] else F(1)
          if ratio>bound:raise ValueError((k,ds,offsets,j,ratio,bound))
          count+=1
print('q5 exact conditioning inequalities',count)
