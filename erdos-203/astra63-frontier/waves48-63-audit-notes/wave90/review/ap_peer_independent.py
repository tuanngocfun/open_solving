from itertools import combinations,product
import json
import argparse
from pathlib import Path
from collections import Counter

def demand(ok,x):
    if not ok: raise ValueError(x)
args=argparse.ArgumentParser();args.add_argument('--repo',type=Path,required=True);args.add_argument('--out',type=Path,required=True);opt=args.parse_args()
base=opt.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
# A different normalization enumeration: D, then A, then construct all B subsets
# from admissible y. Normalized C omits +1,-1; A,B,D each have sum 0.
q=17
centered={k:[x for x in combinations(range(q),k) if not sum(x)%q] for k in (3,4,9,10,11)}
peer=json.loads((base/'wave79/review/q17/independent_q17.json').read_text())
record={}
for family in peer:
    a,b,c,d=family['shape']; m=family['m']; normals=set()
    for D in centered[d]:
      ds=set(D)
      for A in centered[a]:
        aset=set(A)
        allowed=[y for y in range(q) if all((s-y)%q not in aset or (s+(m-1)*y)%q in ds for s in (1,-1))]
        for B in combinations(allowed,b):
          if not sum(B)%q:
            normals.add((A,B,tuple(x for x in range(q) if x not in (1,q-1)),D))
    expanded={tuple(tuple(sorted((u*x)%q for x in S)) for S in st) for u in range(1,9) for st in normals}
    supplied={tuple(tuple(sorted(S)) for S in e['cover']) for e in family['entries']}
    demand(expanded==supplied,('cover census mismatch',family['shape'],len(expanded),len(supplied)))
    record[str(family['shape'])]={'normalized':len(normals),'expanded':len(expanded)}
# Canonical unrestricted D-injectivity and exact attainable 21 output slots.
# Exhaust every nontrivial slope mod q^2 for each q; sample all possible valuations
# at larger r with representative unit digits.
N=0
pairs=list(product(range(-5,6),repeat=2)); sums=Counter(x+y for x,y in pairs)
demand(len(sums)==21 and min(sums.values())==1,'sum multiplicities')
for q in (23,29,31,47,53):
  for r in range(2,7):
    Q=q**r
    ms={-1+q*t for t in range(1,q)} if r==2 else {-1+q**v*u for v in range(1,r) for u in (1,2,q-1)}
    for m in ms:
      values={(x+m*y)%Q for x,y in pairs}
      demand(len(values)==121,('not injective',q,r,m))
      C={x%Q for x in range(-9,10)};D={(-5-5*m)%Q,(5+5*m)%Q}
      demand(len(C)+len(D)==21 and all((x+y)%Q in C or (x+m*y)%Q in D for x,y in pairs),('bad cover',q,r,m))
      N+=1
out={'status':'PASS','q17_census':record,'canonical_unrestricted_samples':N,'proof_scope':'q>=23,r>=2,m=-1 mod q but not mod q^r; canonical A=B=[-5,5] only'}
print(out); opt.out.write_text(json.dumps(out,indent=2)+'\n')
