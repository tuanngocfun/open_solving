"""Independent exhaustive subset verification of additive tail penalty inequality."""
from itertools import combinations
from fractions import Fraction
from math import prod
import json
results=[]
for cut,atoms in [(91,(11,17,19,23,41,43,47)),(91,(5,11,41,47)),(123,(13,17,19,23,29,43,47,53)),(123,(11,13,17,19,47))]:
 def loss(d):
    n=((cut+d-1)//d)*d
    return Fraction(1,cut)-Fraction(1,n)
 margins=[]
 for s in range(2,len(atoms)+1):
  for ps in combinations(atoms,s):
    margins.append((loss(prod(ps))-sum(map(loss,ps)),ps))
 margin,ps=min(margins)
 if margin<0: raise RuntimeError((cut,atoms,margin,ps))
 results.append(dict(cut=cut,atoms=atoms,subsets=len(margins),min_margin=str(margin),binding=ps))
print(json.dumps(results))
