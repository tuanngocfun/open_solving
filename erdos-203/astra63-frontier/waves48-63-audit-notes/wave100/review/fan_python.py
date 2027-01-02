"""Standalone independent Wave100 fixed-period fan upper-bound verification.
No Wave100 implementation imports. Python integers only, exact deterministic sieve.
Run: python3 -B fan_python.py
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from hashlib import sha256
import json

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def factor_period(period, limit=332641):
    g = gcd(2**period-1, 3**period-1)
    sieve = bytearray(b'\x01')*(limit+1)
    sieve[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    remainder=g
    factors=[]
    for p in range(2,limit+1):
        if sieve[p] and remainder%p==0:
            k=0
            while remainder%p==0:
                remainder//=p
                k+=1
            factors.append((p,k))
    require(remainder==1,'incomplete factorization')
    require(all(pow(2,period,p)==1 and pow(3,period,p)==1 for p,e in factors), 'period')
    require(g==__import__('math').prod(p**e for p,e in factors),'factor product')
    return g,factors

def exact_grid(period,n):
    side=isqrt(n)+1
    return [(i//side%period,i%side%period) for i in range(n)]

def mask_table(points,p):
    # inverse powers multiply directly; unlike stock, no modular positive-power
    # product followed by Fermat inverse.
    inv2=pow(2,-1,p)
    inv3=pow(3,-1,p)
    m={}
    for i,(a,b) in enumerate(points):
        r= -pow(inv2,a,p)*pow(inv3,b,p)%p
        require((r*pow(2,a,p)*pow(3,b,p)+1)%p==0,'residue arithmetic')
        m[r]=m.get(r,0)|(1<<i)
    require(sum(a.bit_count() for a in m.values())==len(points),'partition count')
    require(__import__('functools').reduce(int.__or__,m.values(),0)==(1<<len(points))-1,'partition union')
    m[0]=0
    return m

def fan(period,n,centers,factors):
    points=exact_grid(period,n)
    require(len(set(points))==n,'duplicate point')
    d={p:mask_table(points,p) for p,e in factors}
    ranked={p:sorted(((a.bit_count(),r,a) for r,a in t.items()),reverse=True) for p,t in d.items()}
    h=sum(row[0][0] for row in ranked.values())
    leaves=[p for p in d if p not in centers]
    best=-1
    best_witness=None
    total=0
    for rtuple in product(*(d[p].items() for p in centers)):
        u=0
        for r,a in rtuple:
            u|=a
        free=~u
        value=u.bit_count()
        witness={p:r for p,(r,a) in zip(centers,rtuple)}
        for p in leaves:
            # Exact max after stable truncation by cardinality. All later
            # bins have no greater cardinality than the current one.
            local_best=-1
            local_r=None
            for size,r,a in ranked[p]:
                if size<=local_best:
                    break
                gain=(a&free).bit_count()
                if gain>local_best:
                    local_best=gain
                    local_r=r
                if local_best==size:
                    break
            value+=local_best
            witness[p]=local_r
        total+=1
        if value>best:
            best=value
            best_witness=witness
    u=0
    for p in centers:
        u|=d[p][best_witness[p]]
    # direct recomputation without truncation at attaining center assignment
    direct=u.bit_count()+sum(max((a&~u).bit_count() for a in d[p].values()) for p in leaves)
    require(direct==best,'direct maximizing witness')
    true_union=0
    for p in d:
        true_union|=d[p][best_witness[p]]
    require(true_union.bit_count()<=best,'witness union')
    result={'period':period,'n':n,'centers':list(centers),'H':h,'H_minus_n':h-n,
            'fan_upper':best,'min_cost':h-best,'gap':best-n,'strict_unsat':best<n,
            'assignments':total,'actual_witness_union':true_union.bit_count(),
            'witness':best_witness,'prime_count':len(factors),
            'point_digest':sha256(json.dumps(points,separators=(',',':')).encode()).hexdigest()}
    return result

def main():
    result={'factors':{},'cases':[]}
    for period,cases in ((65520,((1200,(5,7)),(800,(5,7,11)),(600,(5,7,11,13)))),(55440,((1600,(5,7)),(1000,(5,7,11)),(800,(5,7,11,13))))):
        g,factors=factor_period(period)
        result['factors'][period]={'gcd':str(g),'factors':factors,'remainder':1,'bits':g.bit_length(),'deterministic_sieve_limit':332641}
        for n,centers in cases:
            result['cases'].append(fan(period,n,centers,factors))
    print(json.dumps(result,sort_keys=True,indent=2))

if __name__=='__main__':
    main()
