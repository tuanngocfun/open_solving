#!/usr/bin/env python3
"""Independent direct C/D cover oracle for normalized three-point A."""
import json
from itertools import combinations
from math import comb,isqrt
def require(test,name):
    if not test: raise ValueError(name)
def check_cover(q,m,A,B,C,D):
    return all((a+b)%q in C or (a+m*b)%q in D for a in A for b in B)
def exhaustive(q):
    B=tuple(range(2,q)); full=(1<<q)-1
    n=0; deficit=[]
    for a,b in combinations(range(1,q),2):
        A=(0,a,b)
        for m in range(2,q):
            n+=1; nbr=[0]*q
            for x in A:
                for y in B: nbr[(x+y)%q]|=1<<((x+m*y)%q)
            # Union of right neighbors of unselected left vertices.
            forced=[0]*(full+1)
            dims=[]
            for left_unselected in range(full+1):
                if left_unselected:
                    bit=left_unselected&-left_unselected
                    forced[left_unselected]=forced[left_unselected^bit]|nbr[bit.bit_length()-1]
                c=q-left_unselected.bit_count();d=forced[left_unselected].bit_count()
                if c+d<q-1:raise ValueError('lower bound false')
                if c+d==q-1:
                    require((c*m*m+d-(c*m+d)**2)%q==0,'power sum condition')
                    dims.append([c,d])
            if dims:
                deficit.append(dict(A=A,m=m,dims=dims))
    require(n==(q-2)*comb(q-1,2),'normalization count')
    require(len(deficit)==(3 if q==5 else 6),'deficit count')
    require(all(all(c in (1,q-2) and c+d==q-1 for c,d in r['dims']) for r in deficit),'unexpected dimensions')
    return dict(q=q,graphs=n,deficit=deficit)
def primes(n):
    return [q for q in range(5,n+1) if all(q%d for d in range(2,isqrt(q)+1))]
if __name__=='__main__':
    rows=[exhaustive(q) for q in [5,7,11]]
    pcount=0
    for q in primes(293):
        B=set(range(2,q));m=3*pow(2,-1,q)%q
        require(check_cover(q,m,{0,m,2*m%q},B,{2},set(range(q))-{m,2*m%q}),'extreme')
        require(check_cover(q,pow(m,-1,q),{0,1,2},B,set(range(q))-{1,2},{2*pow(m,-1,q)%q}),'reciprocal extreme')
        roots=[t for t in range(2,q) if (3*t*t+2*t+3)%q==0]
        require(len(roots)==(0 if q%8 in (5,7) else 2),'quadratic root count')
        pcount+=1
    print(json.dumps(dict(exhaustive=rows,quadratic_and_extreme_prime_cases=pcount,total_graphs=sum(r['graphs'] for r in rows)),indent=2))
