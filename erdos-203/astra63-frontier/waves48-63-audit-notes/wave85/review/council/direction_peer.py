#!/usr/bin/env python3
"""Independent exact directional bounds audit, no source T03 imports."""
import json, math, itertools, argparse, random
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from collections import defaultdict

def require(condition, message):
    if not condition: raise ValueError(message)

@lru_cache(None)
def factors(n):
    result=[]
    d=2
    while d*d<=n:
        if n%d==0:
            result.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:result.append(n)
    return tuple(result)

@lru_cache(None)
def order(p):
    require(p>3 and factors(p)==(p,),('prime',p))
    e=p-1
    for q in factors(e):
        while e%q==0 and pow(2,e//q,p)==1 and pow(3,e//q,p)==1:e//=q
    return e

def direction(q,p,e):
    # Normalize by generator of the order-q subgroup, independently using the
    # actual kernel condition 2^(e/q)*3^(e/q)^j=1 rather than provided logs.
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    require((a,b)!=(1,1),('trivial',p,e,q))
    if a==1:return (0,1)
    return (1,next(j for j in range(q) if pow(a,j,p)==b))

def scan(L,primes):
    M=sum(F(1,e) for p,e in primes)
    out=[]
    for q in factors(L):
        groups=defaultdict(list)
        for p,e in primes:
            if e%q==0:groups[direction(q,p,e)].append((p,e))
        for d,pe in groups.items():
            W=sum(F(1,e) for p,e in pe)
            pe.sort(key=lambda r:(r[1], r[0]))
            for k in range(1,min(q-1,len(pe))+1):
                S=sum(F(1,e) for p,e in pe[:k])
                B=M-W+F(q,q-k)*(W-S)
                out.append((B,q,d,k,[p for p,e in pe[:k]]))
    return M,min(out),min(r for r in out if r[1]==2)

def synthetic():
    rng=random.Random(85)
    count=0
    for q in (2,3,5):
        directions=[(1,i) for i in range(q)]+[(0,1)]
        for _ in range(20):
            # All offsets fully enumerated for each small abstract model.
            items=[(rng.choice(directions),F(1,q*rng.randint(1,7))) for i in range(4)]
            bg=F(1,11)
            M=bg+sum(w for _,w in items)
            bounds=[]
            for d in directions:
                weights=sorted([w for v,w in items if v==d],reverse=True)
                W=sum(weights,F(0))
                for k in range(1,min(q-1,len(weights))+1):
                    bounds.append(M-W+F(q,q-k)*(W-sum(weights[:k],F(0))))
            B=min(bounds)
            for os in itertools.product(range(q),repeat=4):
                actual=min(bg+sum(q*w for ((a,b),w),o in zip(items,os) if (a*x+b*y)%q==o)
                    for x,y in itertools.product(range(q),repeat=2))
                require(actual<=B,('counterexample',q,items,os,actual,B))
                count+=1
    return count

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--review',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    prior=json.loads((a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave84/review/ge100/independent.json').read_text())
    current=json.loads((a.review/'ge100/independent.json').read_text())
    gcds={int(r.split()[0]):int(r.split()[1],16) for r in (a.review/'ge100/direct_gcd.tsv').read_text().splitlines()}
    expected={r['L']:r for r in json.loads((a.review/'integer/direction_scan.json').read_text())['rows']}
    out={}
    for r in prior['certified_rows']+prior['promoted_full_G']+current['rows']:
        L=r['L']
        if 'factors' in r:
            fac=[(p,e,v) for p,e,v in r['factors']]
            G=int(r['gcd_hex'],16)
        else:
            fac=[(p,order(p),v) for p,v in r['known_prime_valuations']]
            if r['residual']>1:fac.append((r['residual'],r['residual_order'],1))
            G=gcds[L]
        require(L not in out,'duplicate period')
        require(len({p for p,e,v in fac})==len(fac),'duplicate primes')
        require(math.prod(p**v for p,e,v in fac)==G,'product mismatch')
        require(all(order(p)==e and L%e==0 for p,e,v in fac),'order mismatch')
        M,best,q2=scan(L,[(p,e) for p,e,v in fac])
        ex=expected[L]
        require(M==F(ex['total_additive_mass']) and best[0]==F(ex['best_fiber_average_ub']) and q2[0]==F(ex['q2_best_fiber_average_ub']),('bound mismatch',L))
        require(best[0]<1 and q2[0]<1,'no obstruction')
        out[L]={'mass':str(M),'best':str(best[0]),'q':best[1],'direction':best[2],'k':best[3],'selected':best[4],'q2':str(q2[0])}
    require(set(out)==set(expected),'period set mismatch')
    result={'status':'PASS','verified_complete_periods':len(out),'synthetic_offset_assignments':synthetic(),'new_period_exclusions':0,'rows':out}
    a.out.write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='rows'})
if __name__=='__main__':main()
