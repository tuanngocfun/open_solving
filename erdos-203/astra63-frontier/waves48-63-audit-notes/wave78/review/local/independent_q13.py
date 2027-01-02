"""Standalone exact second q13 solver, with explicit enumeration of supercovers."""
from itertools import product, combinations_with_replacement
from collections import Counter
from math import comb
import json
q=13
A=(1,2,11,12); B=(0,1,2,3,4,5,8,9,10,11,12)
C=(0,1,2,6,7,11,12); D=(4,5,6,7,8,9)
R=set(range(q)); E={( (a+b)%q,(a+2*b)%q) for a,b in product(A,B)}
# Enumerate D first rather than C first.
minimals=[]
for mask in range(1<<q):
 d={z for z in R if (mask>>z)&1}
 c={u for u,v in E if v not in d}
 if all(any(v==y and u not in c for u,v in E) for y in d):
  minimals.append((tuple(sorted(c)),tuple(sorted(d))))
hist=Counter(len(c)+len(d) for c,d in minimals)
def cover(cd):
 return all(u in cd[0] or v in cd[1] for u,v in E)
def lift(base, extra):
 # Label each lift of a projected residue separately.
 labels=[(0,a) for a in A]+[(1,b) for b in B]+[(2,c) for c in base[0]]+[(3,d) for d in base[1]]+list(extra)
 n=len(labels)+1
 opts=[]
 for a,b in product(A,B):
  eq=[]
  for j,s in enumerate(labels):
   fam,z=s
   if fam not in (2,3): continue
   powm=1 if fam==2 else 2
   w=a+powm*b
   if w%q!=z: continue
   r=[0]*(n+1)
   r[labels.index((0,a))]=1;r[labels.index((1,b))]=powm;r[j]=-1
   if fam==3:r[n-1]=b
   r[-1]=-(w-z)//q
   eq.append(tuple(x%q for x in r))
  if not eq:return None
  opts.append(eq)
 opts.sort(key=len)
 def push(basis,eq):
  row=list(eq)
  for i in range(n):
   c=row[i]
   if c==0:continue
   if i in basis:
    row=[(x-c*y)%q for x,y in zip(row,basis[i])]
   else:
    inv=pow(c,-1,q)
    return basis | {i:tuple(x*inv%q for x in row)}
  return None if row[-1] else basis
 def search(i,basis):
  if i==len(opts):return basis
  for v in opts[i]:
   b=push(basis,v)
   if b is not None:
    w=search(i+1,b)
    if w is not None:return w
  return None
 b=search(0,{})
 if b is None:return None
 x=[0]*n
 for i in sorted(b,reverse=True):
  x[i]=(b[i][-1]-sum(b[i][j]*x[j] for j in range(i+1,n)))%q
 S=[set() for _ in range(4)]
 for i,(j,z) in enumerate(labels):S[j].add(z+q*x[i])
 m=2+q*x[-1]
 if not all((a+b)%(q*q) in S[2] or (a+m*b)%(q*q) in S[3] for a,b in product(*S[:2])):
  raise ValueError('invalid witness')
 return {'m':m,'sets':[sorted(t) for t in S],'K':len(S[2])+len(S[3])}
cases=[]
for dadd in [None]+sorted(R-set(D)):
 base=(C,D if dadd is None else tuple(sorted((*D,dadd))))
 slots=[(2,z) for z in C]+[(3,z) for z in base[1]]
 n=len(slots)
 for K in range(n,17):
  tested=0
  for extra in combinations_with_replacement(slots,K-n):
   tested+=1
   got=lift(base,extra)
   if got is not None:raise ValueError((dadd,K,extra,got))
  cases.append({'dadd':dadd,'K':K,'tests':tested})
# Check both exact footprint single-family exceptions independently, and output complete witnesses.
examples={}
for name,base,top in [('pureC',(tuple(sorted(R)),()),15),('pureD',((),tuple(sorted(R))),16)]:
 slots=[(2,z) for z in base[0]]+[(3,z) for z in base[1]]
 for ex in combinations_with_replacement(slots,top-len(slots)):
  w=lift(base,ex)
  if w:
   examples[name]=w;break
 if name not in examples: raise ValueError(name)
# Arbitrary projected replacement: every cover contains an inclusion-minimal cover.
all_slots=[(2,z) for z in sorted(R)]+[(3,z) for z in sorted(R)]
arbitrary_counts={}
for K in (13,14):
 tested=0
 for base in minimals:
  ne=K-sum(map(len,base))
  if ne<0: continue
  for extra in combinations_with_replacement(all_slots,ne):
   tested+=1
   w=lift(base,extra)
   if w is not None: raise ValueError(('arbitrary',K,base,extra,w))
 arbitrary_counts[K]=tested
# Retain canonical projections, but allow extra residues (not just extra lift copies).
retain_counts={}
for K in (13,14,15,16):
 tested=0
 for extra in combinations_with_replacement(all_slots,K-13):
  tested+=1
  w=lift((C,D),extra)
  if w is not None: raise ValueError(('retain',K,extra,w))
 retain_counts[K]=tested
print(json.dumps({'arbitrary_counts':arbitrary_counts,'retain_counts':retain_counts,'minimal_hist' :dict(sorted(hist.items())), 'unique_minimal_C7_D7':[s for s in minimals if len(s[0])<=7 and len(s[1])<=7], 'canonical_and_supercovers_cases':cases,'total_tests':sum(r['tests'] for r in cases),'counterexamples':examples},sort_keys=True))
