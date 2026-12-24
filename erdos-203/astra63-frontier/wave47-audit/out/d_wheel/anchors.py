from itertools import product,combinations
from fractions import Fraction
from math import lcm
ps=[5,7,11,13]
M=60
maps={}
for p in ps:
    x=[pow(2,i,p) for i in range(M)];y=[pow(3,j,p) for j in range(M)]
    b={}
    for i,j in product(range(M),repeat=2):
        z=x[i]*y[j]%p;b[z]=b.get(z,0)|(1<<(i*M+j))
    maps[p]=list(b.values())
print('orders',[(p,len(maps[p])) for p in ps]);best={}
for k in range(2,5):
    for subset in combinations(ps,k):
        m=max((__import__('functools').reduce(int.__or__,bs)).bit_count() for bs in product(*(maps[p] for p in subset)))
        L=lcm(*(len(maps[p]) for p in subset));saving=sum((Fraction(1,len(maps[p])) for p in subset),Fraction(0))-Fraction(m,M*M)
        print(subset,L,m,saving,(10**12*saving.numerator)//saving.denominator)
        best[L]=max(best.get(L,0),10**12*saving.numerator//saving.denominator)
print('TABLE',best)
