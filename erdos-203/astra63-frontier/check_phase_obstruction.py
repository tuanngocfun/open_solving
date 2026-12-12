from fractions import Fraction as F
from itertools import combinations

def support(n):
    out=set()
    n=abs(n)
    assert n
    for p in range(2,n+1):
        while n%p==0:
            out.add(p)
            n//=p
        if n==1: break
    return out

def res(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p

sets={
    1: (F(1,2),F(1,4),F(3,2),F(2,3),F(9,16)),
    2: (F(1),F(1,2),F(1,4),F(3,2),F(2,3)),
    3: (F(1),F(2),F(3,2),F(4),F(2,3)),
    4: (F(1),F(1,2),F(2),F(3),F(1,3),F(3,4)),
}
for h, members in sets.items():
    allowed={2,3,5} if h!=4 else {2,3,5,7}
    assert all(res(x,5)!=h and support((x+1).numerator)<=allowed for x in members)
    assert all(support((x-y).numerator)<=allowed for x,y in combinations(members,2))
    if h==4: assert len({res(x,7) for x in members})==6
members=F(1),F(2),F(3),F(1,2),F(1,3),F(8),F(1,8)
assert all(support((x+1).numerator)<={2,3} for x in members)
collisions={(x,y,p,res(x,p)) for x,y in combinations(members,2) for p in support((x-y).numerator) if p>7}
assert collisions=={(F(3),F(1,8),23,3),(F(1,3),F(8),23,8)}
print('All residue cases for the six-phase obstruction checked.')
