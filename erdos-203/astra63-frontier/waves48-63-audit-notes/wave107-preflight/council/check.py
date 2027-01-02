from pathlib import Path
from itertools import combinations
import json,hashlib,subprocess
P=Path(__file__).resolve().parent.parent/'domain/repo'
p=P/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave105/review/h3all/all48.json'
raw=p.read_bytes()
ledger=json.loads(raw)
def verify(row,a,b,c,d,q,m):
 matches=[r for r in ledger['w7_w8_verifications'] if r['row_index']==row and r['q']==q and r['m']==m and r['tuple']==[a,b,c,d]]
 if len(matches)!=1: raise ValueError('ledger mismatch')
 # Independent raw unnormalized A census, normalize B only via affine transform of y.
 F=set(range(q)); B=F-{0,1}
 cnt=good=0; minc=q; witness=None
 for A in combinations(range(q),a):
  # invert v=x+m*y -> y, then u=x+y.
  iv=pow(m,-1,q)
  reverse=[sum(1<<((x+(v-x)*iv)%q) for x in A if ((v-x)*iv)%q in B) for v in range(q)]
  for V in combinations(range(q),q-d):
   req=0
   for v in V: req |= reverse[v]
   size=req.bit_count(); minc=min(minc,size);cnt+=1
   if size<=c:
    good+=1
    if witness is None:
     C={u for u in F if req>>u&1};D=F-set(V)
     if not all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B): raise ValueError('bad witness')
     witness={'A':A,'B':sorted(B),'C':sorted(C),'D':sorted(D)}
 return dict(row=row,q=q,m=m,raw_cases=cnt,positive=good,min_required_c=minc,witness=witness)
print(json.dumps({'sha256':hashlib.sha256(raw).hexdigest(),'head':subprocess.check_output(['git','-C',str(P),'rev-parse','HEAD'],text=True).strip(),'cases':[verify(4,4,11,7,6,13,2),verify(48,11,11,10,10,13,3),verify(48,11,11,10,10,13,9)]},indent=2))
