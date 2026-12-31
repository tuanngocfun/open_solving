#!/usr/bin/env python3
import itertools,json
from w98_forest_overlap_dp import validate_simple_forest
ng=np=fa=cy=0
for n in range(1,6):
 e=list(itertools.combinations(range(n),2))
 for mask in range(1<<len(e)):
  es=[x for i,x in enumerate(e) if mask>>i&1]
  worst=-999
  for sub in range(1<<n):
   k=sub.bit_count()
   t=sum(sub>>i&1 and sub>>j&1 for i,j in es)
   worst=max(worst,t-max(k-1,0));np+=1
  good=worst<=0
  if good:fa+=1
  else:cy+=1
  if validate_simple_forest(list(range(n)),es)[0]!=good:raise RuntimeError((n,es))
  ng+=1
print(json.dumps({'graphs':ng,'patterns':np,'forests':fa,'cyclic':cy},indent=2))
