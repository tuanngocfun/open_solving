"""Small exhaustive control for the cyclotomic punctured-fibre lemma."""
from itertools import combinations, product
from fractions import Fraction

def lines(q,A):
    N=q**A
    points=list(product(range(N),repeat=2))
    target=sum(1<<i for i,(x,y) in enumerate(points) if x%q or y%q)
    masks=set()
    for j in range(1,A+1):
        n=q**j
        normals=[(1,b) for b in range(n)]+[(a,1) for a in range(0,n,q)]
        for a,b in normals:
            for h in range(1,n):
                mask=sum(1<<i for i,(x,y) in enumerate(points) if (a*x+b*y-h)%n==0)
                masks.add(mask)
    return target, sorted(masks)

def exhaust(q,A):
    t,m=lines(q,A)
    minimum=2*(q-1)
    if q==3 and A==2:
        # By monotonicity testing exactly minimum-1 suffices.
        assert len(m)==104
    for subset in combinations(m,minimum-1):
        u=0
        for mask in subset:
            u|=mask
        assert u&t!=t
    upper=[(axis,h) for axis in range(2) for h in range(1,q)]
    assert len(upper)==minimum
    assert all(any(z[axis]%q==h for axis,h in upper)==bool(z[0]%q or z[1]%q)
               for z in product(range(q**A),repeat=2))
    print(f"q={q}, depth {A}: {len(m)} candidate cosets; minimum {minimum}.")

if __name__=='__main__':
    exhaust(3,1)
    exhaust(3,2)
    # On (Z/4q)^2 independent 4-cell and q-origin match the exact formula.
    for q in (3,5,7,11):
        mod=4*q
        cells=sum(1 for x,y in product(range(mod),repeat=2)
                  if (x%4==2 and y%4==0) or (x%q==0 and y%q==0))
        assert Fraction(cells,mod**2)==1-Fraction(15,16)*(1-Fraction(1,q*q))
