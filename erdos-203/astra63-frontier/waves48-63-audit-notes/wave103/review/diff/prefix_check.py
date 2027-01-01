import json,collections,sys
from pathlib import Path
root=Path(sys.argv[1])
r=json.loads((root/'result.json').read_text())
f=json.loads((root/'factorizations.json').read_text())
def stripped(x):
 for p in (2,3):
  while x%p==0:x//=p
 return x
out=[]
for row in r['all_grids']:
 n=row['n_label'];s=int(n**0.5)+1
 points=[(i//s,i%s) for i in range(n)]
 ds={(a-c,b-d) if (a-c,b-d)>(0,0) else (c-a,d-b) for i,(a,b) in enumerate(points) for c,d in points[i+1:]}
 vals={stripped(abs(2**max(a,0)*3**max(b,0)-2**max(-a,0)*3**max(-b,0))) for a,b in ds}
 ps={int(p) for v in vals for p in f[str(v)]}
 w={p:max(collections.Counter(pow(2,a,p)*pow(3,b,p)%p for a,b in points).values()) for p in ps}
 if any(v<2 for v in w.values()):raise ValueError('heavy')
 x={'n':n,'side':s,'actual_classes':len(ds),'heavy':len(w),'triple':sum(v>=3 for v in w.values()),'qmax':max(w),'tail_excess':{str(Q):sum(v-1 for p,v in w.items() if p>Q) for Q in (50000,200000,1000000)}}
 out.append(x)
 print(x,flush=True)
(root/'prefix_result.json').write_text(json.dumps(out,indent=2))
