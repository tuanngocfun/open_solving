#!/usr/bin/env python3
"""Independent exact mixed geometry check, all q=2,3,5 subsets with k<=q."""
from itertools import combinations
from fractions import Fraction as F
def cap(q,j,k,d):
    if k==0: return 1/(1-min(d,F(j,q)))
    if k>q: return (1-d*F(q,q*q-q+1))/(1-d) if d<=F(q*q-q+1,q*q) else F(q)
    u=j*q+k*(q-1-j)+1; dd=min(d,F(u,q*q))
    return (1-dd*F(q,u))/(1-dd)
def main():
    d=F(3,20)
    for q in [2,3,5]:
        A=sum(1<<y for y in range(q))
        par=[A<<(q*x) for x in range(1,q)]
        trans=[sum(1<<(x*q+(m*x+b)%q) for x in range(q)) for m in range(q) for b in range(q)]
        checks=0
        for j in range(q):
            for c in combinations(par,j):
                U0=0
                for M in c: U0|=M
                for k in range(len(trans)+1 if q<5 else q+1):
                    C=cap(q,j,k,d)
                    for subset in combinations(trans,k):
                        U=U0
                        for y in subset:U|=y
                        n=U.bit_count();m=(U&A).bit_count()
                        if n:
                            dd=min(d,F(n,q*q))
                            # integer cross multiplication for exact cap
                            actual=(1-dd*F(q*m,n))/(1-dd)
                        else:actual=F(1)
                        if actual>C:raise RuntimeError((q,j,k,n,m,actual,C))
                        checks+=1
        print(q,checks,'PASS')
    u=11*11-11+1
    if (1-d*F(11,u))/(1-d)!=F(729,629):raise RuntimeError("q11")
if __name__=='__main__': main()
