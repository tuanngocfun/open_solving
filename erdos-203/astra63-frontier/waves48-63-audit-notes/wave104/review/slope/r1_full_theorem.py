#!/usr/bin/env python3
"""Test closed full-row r1 criterion p odd >=5, N>=4, A1 nonzero."""
from math import comb,isqrt
from pathlib import Path
import json

def ispower(n,p):
    while n%p==0: n//=p
    return n==1

def consistent(N,p):
    b=(-comb(N,3)+(N-2)*comb(N,2))*pow(2,-1,p)%p
    h=(-comb(N,2)-b)%p
    return all((b*comb(N,s)+h*comb(N-2,s)+comb(N,s+2))%p==0 for s in range(N-1))
primes=[p for p in range(5,251) if all(p%d for d in range(2,isqrt(p)+1))]
cnt=0; passed=[]
for p in primes:
    for N in range(4,501):
        got=consistent(N,p)
        want=ispower(N+1,p)
        if got!=want: raise RuntimeError((N,p,got,want))
        cnt+=1
        if got: passed.append((N,p))
result={'status':'PASS','pairs':cnt,'primes':len(primes),'N_range':[4,500],'p_range':[5,250],'survivors':passed,'criterion':'N+1 is a positive power of p, provided A1 != 0 at eps=1'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(f'{cnt}/{cnt} exact matches; {len(passed)} survivors')
