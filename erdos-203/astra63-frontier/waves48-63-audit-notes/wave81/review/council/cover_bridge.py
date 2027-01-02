"""Four-row exact obstruction for fixed singleton lifts of the integer cover."""
from itertools import product
import json
A=(-4,-3,-2,-1,1,2,3,4);B=tuple(range(-5,6));C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8);D=(-3,-1,1,3)
pairs=[(-4,-3),(-4,-2),(-3,-3),(-3,-2)]
expected=[('D',-1),('C',-6),('C',-6),('D',-1)]
signs=(-1,1,-1,1)
labels=[(f,z) for f,ss in zip('ABCD',(A,B,C,D)) for z in ss]
coeff=dict.fromkeys(labels,0);rhs=0
for (a,b),(family,z),sign in zip(pairs,expected,signs):
    c=a+b in C;d=a-b in D
    if c==d or ('C' if c else 'D')!=family or (a+b if c else a-b)!=z:
        raise ValueError('mandatory pair mismatch')
    eq={('A',a):1,('B',b):1 if c else -1,(family,z):-1}
    for label,w in eq.items(): coeff[label]+=sign*w
    rhs+=sign*(0 if c else -b)
if any(coeff.values()) or abs(rhs)!=1: raise ValueError('bad rectangle')
checked=0
for q in (17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101):
    for (a,b),(f,z) in zip(pairs,expected):
        options=[('C',x) for x in C if (a+b-x)%q==0]+[('D',x) for x in D if (a-b-x)%q==0]
        if options!=[(f,z)]: raise ValueError((q,a,b,options))
    for r in (1,2,3):
        n=q**r
        if any((a+b)%n not in {x%n for x in C} and (a-b)%n not in {x%n for x in D} for a,b in product(A,B)): raise ValueError(n)
        checked+=1
print(json.dumps({'mandatory_pairs':[[a,b,f,z] for (a,b),(f,z) in zip(pairs,expected)],
                  'row_signs':signs,'all_coefficients_cancel':True,'unit_rhs':rhs,
                  'tested_prime_power_integer_covers':checked,
                  'scope':'fixed singleton projections, every q>=17, all r>=1'},indent=2))
