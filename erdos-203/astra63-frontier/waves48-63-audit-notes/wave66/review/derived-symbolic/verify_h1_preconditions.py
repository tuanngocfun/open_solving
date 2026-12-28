#!/usr/bin/env python3
"""Exact nonidentity witnesses for M1(C,D) determinant, a/b unit conditions.
Translation normalization remains conditional on the geometric model.
"""
from math import comb,isqrt

def need(c,msg):
    if not c: raise ValueError(msg)

def check(p,m):
    need(p>=2 and all(p%d for d in range(2,isqrt(p)+1)), 'prime required')
    def K(u,v,c,d):
        if min(u,v,c,d)<0 or u+v!=c+d:
            return 0
        return sum(comb(c,j)*comb(d,v-j)*pow(m,v-j,p)
                   for j in range(max(0,v-d),min(v,c)+1))%p
    count=0
    for b in range(3,22):
        for a in range(3,b+1):
            need(a%p and b%p,'normalization cardinality zero')
            for d in range(2,(a+b-2)//2+1):
                c=a+b-2-d
                # w=1, t=0,1. Independent binomial extraction.
                row=[(K(a-2+t,b-1-t,c-1,d),K(a-2+t,b-1-t,c,d-1)) for t in (0,1)]
                det=(row[0][0]*row[1][1]-row[0][1]*row[1][0])%p
                need(det, f'(a,b,c,d)={(a,b,c,d)} -> singular CD minor')
                count+=1
    need(count==1855,'census mismatch')
    print(f'p={p}, m={m}: {count}/1855 M1(C,D) determinants nonzero; cardinalities a,b units')

if __name__=='__main__':
    check(1000000007,1234567)
    check(1000000009,2345678)
    print('PASS: Q(m) generic translation normalization preconditions, not all finite slopes.')
