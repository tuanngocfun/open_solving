#!/usr/bin/env python3
"""Verify atom logs and exact density via gcd minors, no floats, -O safe."""
from itertools import combinations
from math import gcd,prod,isqrt,lcm

def require(c,m):
    if not c:raise ValueError(m)
def factors(n):
    fs=[];k=2
    while k*k<=n:
        if n%k==0:
            fs.append(k)
            while n%k==0:n//=k
        k+=1
    if n>1:fs.append(n)
    return fs
def determinant(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1])
spec=[(114689,68922,57344),(163841,94362,40960),(557057,106800,139264)]
for p,a,d in spec:
    require(factors(p)==[p],'not prime')
    require(pow(3,p-1,p)==1 and all(pow(3,(p-1)//r,p)!=1 for r in factors(p-1)),'not primitive root')
    require(pow(3,a,p)==2 and (p-1)%d==0,'bad log/divisor')
a=[a%d for p,a,d in spec];b=[1]*3;d=[d for p,a,d in spec]
cols=[a,b]+[[d[i] if i==j else 0 for i in range(3)] for j in range(3)]
g=0
for A,B,C in combinations(cols,3):g=gcd(g,determinant(A,B,C))
require(g==16384,'minor gcd mismatch')
index=prod(d)//g
require(index==19964887040,'index mismatch')
print('atom logs verified; exact image index',index,'(density 0 or 1/index)')
# Necessary activation proof brute tests small q (line families varying offsets).
from itertools import product
for q in (2,3,5):
    count=0
    full=(1<<(q*q))-1
    # exact q parallel row slots, all choices of inactive or offsets
    for offs in product(range(-1,q),repeat=q):
        mask=0
        for t in offs:
            if t>=0:
                for x in range(q):mask|=1<<(x*q+t)
        require(mask!=full or -1 not in offs,'full plane missing mandatory line')
        count+=1
    print('q',q,'parallel activation configurations',count)
