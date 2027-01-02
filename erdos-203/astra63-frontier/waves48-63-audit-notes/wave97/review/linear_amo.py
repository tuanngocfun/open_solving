#!/usr/bin/env python3
"""W97 audit: projection-equivalent auxiliary AMO and deterministic size estimates.
Run: python -BO linear_amo.py /path/to/unpacked/W97
Does not solve large SAT instances or modify source.
"""
from itertools import combinations, product
import sys
from pathlib import Path
import json
import random

def seq(n):
    if n <= 1:
        return 0, []
    # Original x variables 1..n, prefix auxiliary s_1..s_(n-1).
    s = lambda i: n + i
    cls = [[-1, s(1)]]
    for i in range(2, n):
        cls.extend([[-i, s(i)], [-s(i-1), s(i)], [-i, -s(i-1)]])
    cls.append([-n, -s(n-1)])
    return n-1, cls

def pair(n):
    return 0, [[-i,-j] for i,j in combinations(range(1,n+1),2)]

def hybrid(n):
    return pair(n) if n <= 5 else seq(n)

def binary(n):
    if n <= 1:
        return 0, []
    bits=(n-1).bit_length()
    return bits, [[-i, n+j+1 if ((i-1)>>j)&1 else -(n+j+1)]
                  for i in range(1,n+1) for j in range(bits)]

def block(n, size=8):
    if n <= size:
        return pair(n)
    groups = [list(range(i, min(i+size,n+1))) for i in range(1,n+1,size)]
    g=len(groups)
    cls=[]
    for k, xs in enumerate(groups, 1):
        cls += [[-i,-j] for i,j in combinations(xs,2)]
        cls += [[-i,n+k] for i in xs]
    aux, sc=seq(g)
    cls += [[n+v if v>0 else -n+v for v in clause] for clause in sc]
    return g+aux,cls

def satisfies(clauses, bits):
    return all(any(bits[abs(v)-1] == (v>0) for v in cl) for cl in clauses)

def exhaustive():
    output={}
    for name, make in [('sequential',seq), ('hybrid',hybrid), ('binary',binary), ('block8',block),('block3',lambda n:block(n,3))]:
        cnt=0; cases=0
        for n in range(13 if name=='block8' else 9):
            a, clauses = make(n)
            for x in product([False,True], repeat=n):
                sols=0
                for y in product([False,True], repeat=a):
                    cnt+=1
                    sols += satisfies(clauses, x+y)
                if bool(sols)!=(sum(x)<=1):
                    raise RuntimeError(f"projection mismatch {name}, {n}, {x}, {sols}")
                cases+=1
        output[name]={'inputs':cases,'combined_assignments':cnt}
    return output

def count(n, scheme):
    if n<=1: return 0,0
    if scheme=='pairwise':return 0,n*(n-1)//2
    if scheme=='sequential':return n-1,3*n-4
    if scheme=='hybrid':return count(n,'pairwise' if n<=5 else 'sequential')
    if scheme=='binary':return (n-1).bit_length(),n*(n-1).bit_length()
    if scheme=='block8':
        if n<=8: return count(n,'pairwise')
        g=(n+7)//8
        t=n%8
        return 2*g-1,n//8*28+t*(t-1)//2+n+3*g-4
    raise ValueError(scheme)

def sizes(n_pts, bins):
    orig=sum(bins)
    schemes={}
    for name in ('pairwise','sequential','hybrid','binary','block8'):
        aux=clauses=0
        for n in bins:
            da,dc=count(n,name);aux+=da;clauses+=dc
        nv=orig+aux
        nc=n_pts+clauses
        schemes[name]={'vars':nv,'aux':aux,'clauses':nc,
                       'within_input_caps':nv<=20000 and nc<=200000,
                       'remaining_clause_budget':200000-nc}
    return {'point_count':n_pts,'original_vars':orig,'encodings':schemes}

def main():
    root=Path(sys.argv[1])
    sys.path.insert(0,str(root))
    from w97_m1_arithmetic_freeze import build_frozen_arithmetic
    results={'exhaustive':exhaustive(),'deterministic_seed_sizes':{}}
    for n in range(1,65):
        for name,maker in [('pairwise',pair),('sequential',seq),('hybrid',hybrid),('binary',binary),('block8',block)]:
            aux,clauses=maker(n)
            if (aux,len(clauses))!=count(n,name):
                raise RuntimeError(f"wrong count {n} {name}")
    for L in [55440,65520]:
        records=build_frozen_arithmetic(L)['prime_records']
        primes=[r['p'] for r in records]
        rng=random.Random(2026097)
        points={(0,0)}
        # Maintain same deterministic seed prefixes as W97, no CEGAR claims.
        out=[]
        for k in [30,120,358,400,600,800,1000]:
            while len(points)<k:
                points.add((rng.randrange(L),rng.randrange(L)))
            # independently calculate number of distinct residue bins.
            # r_p = -inverse(2^a*3^b) is bijective as a map of nonzero products,
            # so counting distinct products avoids dependence on W97 inverse code.
            bins = [len({(pow(2,a,p)*pow(3,b,p))%p for a,b in points}) for p in primes]
            out.append(sizes(k,bins))
        results['deterministic_seed_sizes'][str(L)]=out
    results['status']='PASS'
    print(json.dumps(results,sort_keys=True,indent=2))

if __name__=='__main__':
    main()
