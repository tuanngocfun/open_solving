#!/usr/bin/env python3
"""Exact Wave68 Track A correction; inputs pinned by parent audit.
Usage: python3 -B -O script.py PATH_TO_W68_ORIGINAL.py PATH_TO_W67_CACHE.json
"""
import itertools
import json
import runpy
import sys
from collections import defaultdict


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def determinant(v,w,q):
    return (v[0]*w[1]-v[1]*w[0])%q


def normal_orbit(shape,q,m):
    """Compute re-labeling normal form using equation covectors, not geometric slopes."""
    ns=[(1,0),(0,1),(1,1),(1,m)]
    a,b,c,d=shape
    sizes=[q-a,q-b,c,d]
    orbit=set()
    for perm in itertools.permutations(range(4)):
        U,V,W,Z=[ns[i] for i in perm]
        A=determinant(W,V,q); B=determinant(U,W,q)
        C=determinant(Z,V,q); D=determinant(U,Z,q)
        # W=aU+bV and Z=cU+dV. Normalize x'=aU,y'=bV.
        # Then Z is proportional to x'+m' y', with m'=ad/(bc).
        mp=(A*D*pow(B*C%q,-1,q))%q
        orbit.add((tuple(sizes[i] for i in perm),mp))
    return min(orbit),len(orbit)


def posneg(q,lo,hi):
    return {sg*x%q for sg in (1,-1) for x in range(lo,hi+1)}


def private_witnesses():
    cases=0
    for q in range(5,102,2):
        s=(q-1)//2;m=(q+1)//2
        for t in range(1,s):
            A=posneg(q,1,s-t+1)
            B={y%q for y in range(-t,t+1)}
            C={z%q for z in range(1-t,t)}|{s,q-s}
            D=posneg(q,t//2+1,s-(t+1)//2)
            def masks(x,y):
                return (x not in A,y not in B,(x+y)%q in C,(x+m*y)%q in D)
            check(masks(0,0)==(True,False,True,False),(q,t,'origin'))
            check(masks(0,t)==(True,False,False,False),(q,t,'first private witness'))
            check(masks(1,q-1)==(False,False,True,False),(q,t,'second private witness'))
            check(sum(masks(1,0))==1,(q,t,'min'))
            check(sum(masks(0,s))==4,(q,t,'max'))
            cases+=1
    print(f'PRIVATE_WITNESSES_AND_MIN_MAX {cases}/{cases} all odd q<=101 PASS')


def main():
    if len(sys.argv)!=3:
        raise SystemExit(__doc__)
    old_impl=runpy.run_path(sys.argv[1])['s4_orbit_of_tuple']
    with open(sys.argv[2],encoding='utf-8') as f:
        entries=json.load(f)['tested']
    old=defaultdict(list);new=defaultdict(list)
    for row,shape,q,m,status,dets in entries:
        oldk=old_impl(*shape,q,m)[0]
        newk=normal_orbit(shape,q,m)[0]
        old[(q,oldk)].append((row,q,m))
        new[(q,newk)].append((row,q,m))
    os={tuple(sorted(x)) for x in old.values()}
    ns={tuple(sorted(x)) for x in new.values()}
    print('ORIGINAL_CLASSES',len(old),'CORRECTED_CLASSES',len(new))
    print('PARTITIONS_IDENTICAL',len(os&ns),'ORIGINAL_ONLY',len(os-ns),'CORRECTED_ONLY',len(ns-os))
    check((len(entries),len(old),len(new),len(os&ns),len(os-ns),len(ns-os))==(511,440,431,415,25,16),'Unexpected census')
    for shape,q,m in [([8,11,11,6],17,9),([6,11,9,6],17,9),([10,11,11,8],19,10),([8,11,9,8],19,10),([4,11,7,6],13,2)]:
        print('SHAPE',shape,'q,m',q,m,'old',old_impl(*shape,q,m),'corrected',normal_orbit(shape,q,m))
    print('CORRECTED_GROUP_EXAMPLE',sorted(ns-os,key=lambda x:(len(x),x),reverse=True)[0])
    private_witnesses()

if __name__=='__main__':
    main()
