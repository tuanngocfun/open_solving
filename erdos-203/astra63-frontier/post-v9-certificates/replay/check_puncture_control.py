"""Actual cube-hybrid witness against monotonicity of exact higher-depth pairs."""
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt
for p,a,b in [(151,70,81),(251,235,16)]:
    assert all(p%d for d in range(2,isqrt(p)+1))
    assert gcd(gcd(a,b),p-1)==1
    fs=[r for r in range(2,p) if (p-1)%r==0 and all(r%d for d in range(2,isqrt(r)+1))]
    assert all(pow(6,(p-1)//r,p)!=1 for r in fs)
    assert (pow(6,a,p),pow(6,b,p))==(2,3)
t=next(t for t in range(1,6*151*251) if gcd(t,6)==1 and t%151==150 and t%251==216)
m=t**15
assert gcd(m,6)==1
assert (-pow(m,-1,151))%151==1
assert (-pow(m,-1,251))%251==pow(6,80,251)
G=tuple(product(range(25),repeat=2))
hit={(k,l) for k,l in G if (20*k+l)%25==0 and (10*k+l-5)%25==0}
S={(k,l) for k,l in G if k%5 or l%5}
assert {(k%5,l%5) for k,l in hit}=={(2,0)}
before,after=F(len(hit),len(G)),F(len(hit&S),len(S))
assert (before,after,after/before)==(F(1,125),F(1,120),F(25,24))
print("actual full-order pair p=151,251: CRT t",t,"flat",before,"punctured",after,"ratio",after/before)
