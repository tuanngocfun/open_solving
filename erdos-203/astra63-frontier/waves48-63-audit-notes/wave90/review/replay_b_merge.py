import sys
from pathlib import Path
byid={}
for p in sys.argv[1:-1]:
 for line in Path(p).read_text().splitlines():
  ss=line.split()
  if len(ss)!=3: raise ValueError('partial line')
  l=int(ss[0]); gg=tuple(int(i,16) for i in ss[1:])
  if l in byid and byid[l]!=gg: raise ValueError('route mismatch')
  if gg[0]!=gg[1]:raise ValueError('route mismatch')
  byid[l]=gg
with Path(sys.argv[-1]).open('w') as f:
 for l,(a,b) in sorted(byid.items()): f.write(f'{l} {a:x} {b:x}\n')
