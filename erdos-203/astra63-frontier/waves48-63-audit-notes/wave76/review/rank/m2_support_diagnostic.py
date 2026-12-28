#!/usr/bin/env python3
"""Independent necessary finite prime support for M2 nullity>=2 conditional K0=0; no factorization beyond <=101."""
import sympy as s
from math import comb,gcd
from itertools import combinations
x=s.Symbol('m')
P=lambda a:s.Poly(a,x,domain=s.ZZ)
def cf(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:return P(0)
    return P(sum(comb(c,v-j)*comb(d,j)*x**j for j in range(max(0,v-c),min(d,v)+1)))
def strip(p, roots=(0,1)):
    if p.is_zero:return p
    for z in roots:
        f=P(x-z)
        while p.eval(z)==0: p=p.exquo(f)
    return p
shapes=[(a,11,a+9-d,d) for a in range(3,12) for d in range(2,(a+9)//2+1)]
print("TRUE_REMAINDER M2 with all active columns; resultant gcd diagnostic only")
for a,b,c,d in shapes:
    mx=max(a,b,c,d)
    K=strip(cf(a-1,b-1,c,d))
    M=[]
    for t in range(3):
        u=a-3+t;v=b-1-t
        M.append([-cf(u+2,v,c,d) if u+2>=a else P(0),-cf(u,v+2,c,d) if v+2>=b else P(0),cf(u,v,c-2,d),cf(u,v,c,d-2)])
    minors=[strip(P(s.Matrix([[M[i][j].as_expr() for j in cols] for i in range(3)]).det())) for cols in combinations(range(4),3)]
    G=K
    for f in minors:G=s.gcd(G,f)
    cont=abs(int(G.content()))
    G=G.primitive()[1]
    rr=[abs(int(s.resultant(K,f,x))) for f in minors if not f.is_zero]
    R=gcd(*rr)
    if G.degree()>0:
        print((a,b,c,d),'GENERIC_GCD',G.as_expr())
    elif R:
        V=R;small={}
        for p in s.primerange(2,102):
            p=int(p)
            if V%p==0:
                e=0
                while V%p==0:V//=p;e+=1
                small[p]=e
        print((a,b,c,d),'FINITE',R.bit_length(),'small',small,'resid',V)
    else:print((a,b,c,d),'PAIR_RESULTANTS_ALL_ZERO despite gcd1; requires Bezout')
