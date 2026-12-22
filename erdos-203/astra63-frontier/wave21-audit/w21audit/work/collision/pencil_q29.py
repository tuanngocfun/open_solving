from math import gcd,isqrt,lcm,prod
q=29
P=[51157,9803,1277,1567,7309,8933,104053,523,16763,9397,1451,1973,2437,1741,929,109621,25579,4931,195751,11311,103357,59,11369,9281,179453,41413,349,233,5801,143551]
A=[5,7,13,17,19,37,73,97]
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
require(len(P)==30 and len(set(P))==30 and not set(P)&set(A),'multiplicity')
L=lcm(*((p-1)//q for p in P))
require(L%144==0 and L%q!=0,'prior lattice')
for slope,p in enumerate(P):
    require(all(p%r for r in range(2,isqrt(p)+1)),'prime')
    e=p-1; d=e//q
    require(e%q==0 and d%q!=0 and e%24!=0 and gcd(p,385)==1 and e<=5_000_000,'stage/branch/wheel')
    n=e; r=2
    while n>1:
        if n%r==0:
            require(r<=q and not(pow(2,e//r,p)==pow(3,e//r,p)==1),'order')
            while n%r==0:n//=r
        r+=1
        if r*r>n and n>1:r=n
    a=pow(2,d,p); b=pow(3,d,p)
    if slope<q:require(a!=1 and pow(a,slope,p)==b,'slope')
    else:require(a==1 and b!=1,'infty')
M=prod(P+A)
m=sum((M//p)*pow(M//p,-1,p)*(-1 if p in P else 1) for p in P+A)%M
require(m>0 and all(m%p==p-1 for p in P) and all(m%p==1 for p in A),'CRT')
require(all(pow(2,L,p)==pow(3,L,p)==1 for p in A),'anchor period')
covered=set()
for x in range(q):
    for y in range(q):
        if any((m*pow(2,L*x,p)*pow(3,L*y,p)+1)%p==0 for p in P):covered.add((x,y))
require(len(covered)==q*q,'cover')
print('PASS: 30 physical full-order primes, 841/841 points, L=',L)
