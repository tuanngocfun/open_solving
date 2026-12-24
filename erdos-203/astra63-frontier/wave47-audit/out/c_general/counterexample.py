from itertools import product
Q=29
A=B={1,28}
C={27,0,2,5};D={1}
alpha=beta=2;Delta=len(C)+len(D)-(alpha+beta-2)
if not all((x+y)%Q in C or (x+2*y)%Q in D for x,y in product(A,B)):raise ValueError('false cover')
if sum(A)%Q or sum(B)%Q:raise ValueError('not centered')
print('centered surviving A=B', sorted(A))
print('C,D',sorted(C),sorted(D),'Delta',Delta)
print('e1(C)=',sum(C)%Q,'e2(A)=',1*28%Q,'e1(D)=',sum(D)%Q)
if Delta!=3 or sum(C)%Q!=5 or 1*28%Q!=28:raise ValueError('counterexample failed')
print('PASS actual affine cover, with nonzero e1(C), e1(D), e2(A) below first moment weight.')
