import json, pathlib, collections, math
from fractions import Fraction as F
def req(x,m):
 if not x:raise ValueError(m)
req(3**256<2**406,'base3 log cert')
S=10**12; known=collections.defaultdict(list)
for line in pathlib.Path('detail.tsv').read_text().splitlines():
 L,d,c,c2,c3=map(int,line.split())
 known[L].append((d,c,c2,c3))
expect={}
for line in pathlib.Path('layer_exclusions.tsv').read_text().splitlines()[1:]:
 L,v2,v3,l=map(int,line.split())
 req(L not in expect,'duplicate')
 expect[L]=(v2,v3,l)
req(len(expect)==94 and set(expect)==set(known),'count')
for L,ds in known.items():
 divs=sorted({d for i in range(1,math.isqrt(L)+1) if L%i==0 for d in (i,L//i)})
 req([d for d,*_ in ds]==divs,'divisor census')
 q2=q3=k=0; exact=F(0); inc=F(0); rounded=0; first=second=0
 for j,(d,c,c2,c3) in enumerate(ds):
  q2+=c2;q3+=c3;K=min(q2,q3)
  exact+=F(c,d)
  exact+=F(K,d)-(F(K,divs[j+1]) if j+1<len(ds) else 0)
  inc+=F(c+K-k,d)
  rounded+=math.ceil(F(c*S,d))+math.ceil(F((K-k)*S,d))
  first+=math.ceil(F(c*S,d))+math.ceil(F(c2*S,d))
  second+=math.ceil(F(c*S,d))+math.ceil(F(c3*S,d))
  req(K>=k,'nonmonotone')
  k=K
 req(exact==inc,'Abel sum mismatch')
 req(exact<=F(rounded,S)<1,'unsafe exclusion')
 req((first,second,rounded)==expect[L] and min(first,second)>=S,'classification mismatch')
print('94/94 distinct periods; divisor census, exact Abel sum, ceiling, both naive bounds and layer exclusion all PASS')
