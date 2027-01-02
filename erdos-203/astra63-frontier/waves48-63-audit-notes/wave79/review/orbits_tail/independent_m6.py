"""Independent exact mass/cofactor relaxation bounds, including width32 strengthening.

Does not import Wave 79. Width16 removes all costly atoms jointly by a
conservative penalty comparison, so no unproven overlapping-upgrade credit.
Width8/16 atoms 7,11 solved in closed form via common multiple 77.
Width32 uses max single-prime penalty (safe lower bound on total tail penalty).
All bounds remain within abstract capped mass/cofactor model.
"""
from math import gcd,lcm
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os,json
base=Path(os.environ.get('ERDOS_REPO_DIR','/tmp/repo_w79'))/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/tail/capacity-1024.tsv'
capdata={int(k):int(c) for q,k,c,nz in (x.split() for x in base.read_text().splitlines()) if q=='13'}
def caps(width,primitive):
 out={2:1,42:1,47:1}
 for k in range(59,59+width):
  if primitive:n=capdata[k]
  else:
   g=gcd(2**(169*k)-1,3**(169*k)-1)
   d=lcm(2,169*k);p=1;n=0
   while p*(1+d*(n+1))<=g:n+=1;p*=1+d*n
  if n:out[k]=n
 return out
def ub_record(offset,cut):
 r=(12-offset)*cut;K=-(-r.numerator//r.denominator)
 return {'K':K,'margin':str(F(12)-offset-F(K-1,cut)),'offset':str(offset)}
def verify_8_16(width,primitive):
 cut=59+width
 cp=caps(width,primitive)
 # Every low slot worth retaining, except where it introduces a constrained prime.
 bad={k:r for k,r in [(47,47),(68,17),(69,23)] if k in cp}
 total_bad_gain=sum((cp[k]*(F(1,k)-F(1,cut)) for k in bad),F(0))
 single_penalties={k:(r-cp[k])*(F(1,cut)-F(1,((cut+r-1)//r)*r)) for k,r in bad.items()}
 # If any bad slot present, at least one single-atom penalty occurs.
 # Dropping all bad slots loses no other low mass and permits satisfying
 # retained 7,11 atoms with at most 16 upgrades. Even this conservative
 # (double-counting) replacement penalty suffices.
 replacement_pen=16*(F(1,cut)-F(1,77))
 if not total_bad_gain<min(single_penalties.values())-replacement_pen:raise ValueError('drop comparison')
 cp={k:c for k,c in cp.items() if k not in bad}
 var={k:c for k,c in cp.items() if k%7==0 or k%11==0}
 fixed={k:c for k,c in cp.items() if k not in var}
 best=None
 for cc in product(*(range(c+1) for c in var.values())):
  lc=dict(fixed)|dict(zip(var,cc))
  ct7=sum(c for k,c in lc.items() if not k%7)
  ct11=sum(c for k,c in lc.items() if not k%11)
  r7=max(0,7-ct7) if ct7 else 0
  r11=max(0,11-ct11) if ct11 else 0
  # Each common tail slot meets both requirements at 77, which is also
  # the cheapest 11-multiple. Pair as much as possible.
  pen=r11*(F(1,cut)-F(1,77))+max(0,r7-r11)*(F(1,cut)-F(1,((cut+6)//7)*7))
  off=sum((c*(F(1,k)-F(1,cut)) for k,c in lc.items()),F(0))-pen
  if best is None or off>best[0]:best=(off,lc,r7,r11)
 return {'width':width,'primitive':primitive,'drop_gain':str(total_bad_gain),'drop_min_pen':str(min(single_penalties.values())),'replacement_penalty':str(replacement_pen),'best_low':best[1],'req7':best[2],'req11':best[3]}|ub_record(best[0],cut)
def verify_32(primitive):
 cut=91;cp=caps(32,primitive);atoms=(11,17,19,23,41,43,47)
 var={k:c for k,c in cp.items() if any(k%r==0 for r in atoms)}
 fixed={k:c for k,c in cp.items() if k not in var}
 best=None;count=0
 for cc in product(*(range(c+1) for c in var.values())):
  lc=dict(fixed)|dict(zip(var,cc));pen=[]
  for r in atoms:
   ct=sum(c for k,c in lc.items() if k%r==0)
   n=max(0,r-ct) if ct else 0
   pen.append(n*(F(1,cut)-F(1,((cut+r-1)//r)*r)))
  off=sum((c*(F(1,k)-F(1,cut)) for k,c in lc.items()),F(0))-max(pen)
  count+=1
  if best is None or off>best[0]:best=(off,lc,pen)
 return {'width':32,'primitive':primitive,'choices':count,'best_low':best[1],'single_atom_penalties':[str(x) for x in best[2]]}|ub_record(best[0],cut)
rows=[verify_8_16(w,p) for w in (8,16) for p in (False,True)]+[verify_32(p) for p in (False,True)]
if [r['K'] for r in rows[:4]]!=[771,772,860,863]:raise ValueError(rows)
print(json.dumps(rows,sort_keys=True))
