#!/usr/bin/env python3
"""Canonicalization of forbidden-line counts and ordered projective covectors."""
import json,sys
from collections import Counter,defaultdict
from itertools import permutations
from pathlib import Path

def det(u,v):
    return u[0]*v[1]-u[1]*v[0]

def canonical(q,m,shape):
    a,b,c,d=shape
    sizes=(q-a,q-b,c,d)
    normals=((1,0),(0,1),(1,1),(1,m))
    orbit=set()
    for ix in permutations(range(4)):
        U,V,W,Z=[normals[i] for i in ix]
        D=det(U,V)%q
        alpha=det(W,V)*pow(D,-1,q)%q
        beta=det(U,W)*pow(D,-1,q)%q
        gamma=det(Z,V)*pow(D,-1,q)%q
        delta=det(U,Z)*pow(D,-1,q)%q
        if (alpha*U[0]+beta*V[0]-W[0])%q or (alpha*U[1]+beta*V[1]-W[1])%q:
            raise ValueError('W decomposition')
        if (gamma*U[0]+delta*V[0]-Z[0])%q or (gamma*U[1]+delta*V[1]-Z[1])%q:
            raise ValueError('Z decomposition')
        mp=alpha*delta*pow(beta*gamma,-1,q)%q
        orbit.add((tuple(sizes[i] for i in ix),mp))
    return min(orbit),len(orbit)

def main():
    data=json.loads(Path(sys.argv[1]).read_text())
    groups=defaultdict(list)
    for row,shape,q,m,status,dets in data['tested']:
        key,n=canonical(q,m,shape)
        groups[(q,key)].append((row,q,m))
    hist=Counter(map(len,groups.values()))
    print('COVECTOR classes=',len(groups),' rows=',sum(map(len,groups.values())),' distribution=',dict(sorted(hist.items())))
    if len(groups)!=431 or hist!=Counter({1:362,2:63,3:1,4:5}):
        raise ValueError('unexpected corrected quotient')
    for q,m,shape in [(17,9,(8,11,11,6)),(19,10,(10,11,11,8)),(13,2,(4,11,7,6))]:
        print('orbit',q,m,shape,canonical(q,m,shape)[1])
    print('COVECTOR_QUOTIENT: PASS (count/slope orbits only)')
if __name__=='__main__':main()
