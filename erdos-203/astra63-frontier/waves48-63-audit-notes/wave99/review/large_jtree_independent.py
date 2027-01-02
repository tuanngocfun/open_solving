#!/usr/bin/env python3
"""Independent exact complete-pool fan bound using Python integer point masks.
No incoming imports. Sieve factors to 332641 and check exact GCD completeness.
All values are mathematical finite-window bounds only.
"""
import itertools
import json
import math

def require(test, message):
    if not test:
        raise ValueError(message)

def prime_pool(period):
    lim = 332641
    sieve = bytearray(b'\x01') * (lim + 1)
    sieve[:2] = b'\x00\x00'
    for p in range(2, math.isqrt(lim) + 1):
        if sieve[p]:
            sieve[p*p::p] = b'\x00' * ((lim-p*p)//p+1)
    G = math.gcd((1<<period)-1, pow(3,period)-1)
    remaining = G
    primes = []
    for p in range(2,lim+1):
        if sieve[p] and remaining % p == 0:
            primes.append(p)
            while remaining % p == 0:
                remaining //= p
    require(remaining == 1, "incomplete factorization")
    return primes

def masks(primes, n):
    points = list(itertools.islice(itertools.product(range(n),range(math.isqrt(n)+1)),n))
    out = {}
    for p in primes:
        table = {}
        for i, (a,b) in enumerate(points):
            r = -pow(pow(2,a,p)*pow(3,b,p)%p,-1,p)%p
            table[r] = table.get(r,0) | (1<<i)
        table[0]=0
        out[p] = table
    return out

def fan(m, centers):
    leaves = [p for p in m if p not in centers]
    H = sum(max(x.bit_count() for x in t.values()) for t in m.values())
    best = -1
    witness = {}
    for rr in itertools.product(*(m[p] for p in centers)):
        U = 0
        for p,r in zip(centers,rr):
            U |= m[p][r]
        val = U.bit_count()
        wr = {}
        for p in leaves:
            count,r = max(((a&~U).bit_count(),r) for r,a in m[p].items())
            val += count
            wr[p] = r
        if val > best:
            best = val
            witness = dict(zip(centers,rr)) | wr
    U = 0
    for p in centers:
        U |= m[p][witness[p]]
    direct = U.bit_count() + sum((m[p][witness[p]]&~U).bit_count() for p in leaves)
    true_union = 0
    for p,r in witness.items():
        true_union |= m[p][r]
    require(direct==best and true_union.bit_count()<=best,"bound witness mismatch")
    return {"centers": centers, "H": H, "max_upper": best, "min_cost": H-best,
            "actual_union_of_witness":true_union.bit_count(),"witness":witness}

def main():
    result={}
    for L in [55440,65520]:
        P=prime_pool(L)
        rows={}
        for n in [100,400]:
            m=masks(P,n)
            base=fan(m,(5,))
            pair=fan(m,(5,7))
            trip=fan({p:m[p] for p in [5,7,13]},(5,7))
            local_forest=fan({p:m[p] for p in [5,7,13]},(5,))
            # deterministic shortlist of center pairs among six smallest pool primes
            alt=[fan(m,c) for c in itertools.combinations(P[:6],2)] if n==400 else [pair]
            alt.sort(key=lambda x:(-x["min_cost"],x["centers"]))
            rows[str(n)]={"H":pair["H"],"H_minus_n":pair["H"]-n,
                          "star_5":base,"fan_5_7":pair,"local_5_7_13":trip,
                          "local_forest_5_7_13":local_forest,
                          "ranked_shortlist":alt,
                          "best_gap":alt[0]["max_upper"]-n,
                          "strict_excluded":alt[0]["max_upper"]<n}
        result[str(L)]={"complete_prime_pool":P,"rows":rows}
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=="__main__": main()
