"""Finite integer identity implies cover over every modulus >=17 at fixed m=-1."""
from itertools import product
A=set(range(-4,5))-{0}
B=set(range(-5,6))
C={0,*[s*k for k in (1,2,3,4,6,8) for s in (1,-1)]}
D={-3,-1,1,3}
pairs=list(product(A,B))
bad=[(a,b) for a,b in pairs if a+b not in C and a-b not in D]
if bad:raise ValueError(bad)
print(f"{len(pairs)}/{len(pairs)} covered; sizes={tuple(map(len,(A,B,C,D)))}; omitted sums={sorted({a+b for a,b in pairs if a+b not in C})}")
