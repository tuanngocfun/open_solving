#!/usr/bin/env python3
"""Independent exact pure covering obstruction: exhaustive core torus + complete period pool."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd,lcm,isqrt
import json,sys
from census import verify_pool
D=Path(__file__).resolve().parent
def need(c,msg):
 if not c: raise RuntimeError(msg)
def direct_group(p,M):
    # Independent multiplicative recurrence, no inherited candidate mask.
    grids={};kpow=1
    for k in range(M):
        z=kpow
        for l in range(M):
            grids[z]=grids.get(z,0)|(1<<(M*k+l))
            z=z*3%p
        kpow=kpow*2%p
    return grids
def exact_core(ps):
    orders=[len(direct_group(p,p-1)) for p in ps]
    M=lcm(*orders)
    maps=[direct_group(p,M) for p in ps]
    # Translation invariance: arbitrary nonempty p0 coset can be translated
    # to target 1. Empty cosets can be replaced by nonempty ones for upper bound.
    need(1 in maps[0],'first identity')
    states=[(maps[0][1],[1])]
    leaves=1
    for dic in maps[1:]:
        states=[(mask|bm,targets+[v]) for mask,targets in states for v,bm in dic.items()]
        leaves*=len(dic)
    best,witness=max((mask.bit_count(),vals) for mask,vals in states)
    cov=F(best,M*M);mass=sum((F(1,e) for e in orders),F(0))
    return dict(primes=ps,orders=orders,M=M,leaves=leaves,covered=best,max_coverage=str(cov),mass=str(mass),loss=str(mass-cov),witness=witness)
def main():
    a=exact_core([5,7,13]);b=exact_core([5,7,13,19])
    print(json.dumps(a));print(json.dumps(b))
    debts=[]
    for c,ps in [(a,[5,7,13,23]),(b,[5,7,13,19,23])]:
        need(gcd(c['M'],11)==1,'CRT')
        u=1-(1-F(c['max_coverage']))*F(10,11)
        loss=F(c['mass'])+F(1,11)-u
        debts.append((set(ps),loss))
        print('CRT',ps,'cov',u,'loss',loss)
    need(debts[0][1]==F(43,396) and debts[1][1]==F(145,1188),'loss mismatch')
    for L in map(int,sys.argv[1:] or [480480,540540,600600,864864,960960,166320,277200,360360,720720,1081080]):
        fn=D/f'pool_{L}.json'
        if not fn.exists(): print(L,'NO_POOL',flush=True);continue
        d=json.loads(fn.read_text());n=verify_pool(d);pool={r['p']:r['e'] for r in d['rows']}
        total=sum((F(1,e) for e in pool.values()),F(0))
        applicable=[(loss,ps) for ps,loss in debts if ps<=pool.keys()]
        loss,ps=max(applicable)
        need(all(pool[p]==e for p,e in [(5,4),(7,6),(13,12),(23,11)]),'orders')
        if 19 in ps:need(pool[19]==18,'e19')
        print(json.dumps(dict(L=L,n=n,sum_inverse=str(total),core=sorted(ps),loss=str(loss),upper=str(total-loss),deficit=str(1-total+loss),excluded=total-loss<1)),flush=True)
if __name__=='__main__':main()
