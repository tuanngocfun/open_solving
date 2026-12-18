"""Arithmetic for the fixed-law thinning lemma, using the pinned exact caps."""
from fractions import Fraction as F
M = 1199
for case,u,expected in (("pure",991265963771,1210),("noncube",991267629941,1210),
                        ("cube",948316868428,1265)):
    U=F(u,10**12)
    N=(M*U.denominator-1)//U.numerator
    assert N*U<M<=(N+1)*U and N+1==expected
    print(case,"requires",N+1,"positive budget margin",M-N*U)
