from collections import defaultdict, Counter
from pathlib import Path
from hashlib import sha256
import struct, json
src=Path('../../src')
P=[tuple(map(int,l.split())) for l in (src/'w105_heavy_weights.tsv').read_text().splitlines()[1:]]
L=[10004400,10208880,10462320]
counts=Counter()
with open('groups.bin','wb') as out:
 out.write(struct.pack('<I',len(P)))
 for p,w,h in P:
  aa=[pow(2,a,p) for a in range(40)]
  bb=[pow(3,b,p) for b in range(50)]
  g=defaultdict(list)
  for a,x in enumerate(aa):
   for b,y in enumerate(bb):
    g[x*y%p].append(a*50+b)
  actual=max(map(len,g.values()))
  if actual!=w: raise ValueError((p,w,actual))
  groups=[z for z in g.values() if len(z)>1]
  base=sum((pow(2,l,p)==pow(3,l,p)==1)<<i for i,l in enumerate(L))
  flags=(1*(p>500)+2*(p>1000)+4*(p>200000)+8*(p in (5,7,11,13)))
  out.write(struct.pack('<III',base,flags,len(groups)))
  for z in groups:
   out.write(struct.pack('<H',len(z)))
   out.write(struct.pack('<'+'H'*len(z),*z))
  counts['groups'] += len(groups)
  counts['points'] += sum(map(len,groups))
  counts['heavy'] += 1
  counts['triples'] += w>=3
  counts['excess'] += w-1
  counts['base_heavy_l0'] += bool(base&1)
  counts['base_heavy_l1'] += bool(base&2)
  counts['base_heavy_l2'] += bool(base&4)
print(json.dumps(counts,indent=2))
print('Input SHA',sha256((src/'w105_heavy_weights.tsv').read_bytes()).hexdigest())
