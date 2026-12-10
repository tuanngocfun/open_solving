"""Exact mod-36 certificate: no finite pure cover with at most 1,199 primes."""

from collections import defaultdict
from math import gcd
from fractions import Fraction as F
from functools import lru_cache
import json
from verify_mod36_order35000 import CAP, verify_pool
from verify_mod36_smooth53 import CERTIFICATE, FIXED, D, POINTS, allowed, factor_int, labels, norm, orbit_representatives, profile, require, crt

SCALE = 10**12

def pick(rows, small_pct=18, large_count=2):
    groups=defaultdict(list)
    for p,e in sorted(rows.items(), key=lambda item: (item[1],item[0])):
        if p not in FIXED:
            for q,a in factor_int(e).items():
                if q>=5 and a==1:
                    groups[q].append(p)
    chosen={}
    used=set(FIXED)
    for q in sorted(groups,reverse=True):
        cap=max(1,q*small_pct//100) if q<=100 else large_count
        directions=set()
        for p in groups[q]:
            if p in used:
                continue
            z=norm(p,rows[p],q)
            if z in directions:
                continue
            chosen.setdefault(q,[]).append(p)
            used.add(p)
            directions.add(z)
            if len(directions)==cap:
                break
    return chosen

def inflation_factors(anchors):
    return {q: F(q, q-len(ps)+1 if len(ps)>1 else q-1) for q,ps in anchors.items()}

def tail_by_g(inflations, g):
    """Bound prod(c_q)/e uniformly over e>CAP with gcd(e,36)=g."""
    s=sorted((q,k) for q,k in inflations.items() if q<=100)
    c = max((f for q,f in inflations.items() if q>100), default=F(1))
    # All large factors are at least 101, and c < 101.
    # Beyond three such factors the slack ratio is strictly decreasing.
    require(1 <= c < 101, "large-coordinate inflation too large")
    large_count=range(4) if c>1 else range(1)
    def visit(i,d,w):
        z=max(w*c**n / max(CAP+1,d*101**n) for n in large_count)
        # Beyond the first crossing, adding a small factor q multiplies
        # every candidate by at most c_q/q < 1.
        if d >= CAP+1:
            return z
        for j in range(i,len(s)):
            q,k=s[j]
            z=max(z,visit(j+1,d*q,w*k))
        return z
    return visit(0,g,F(1))

def row_profiles(rows,anchors,fl,local=None):
    used=set(FIXED)
    for q,ps in anchors.items():
        require(1<=len(ps)<q and not used.intersection(ps), 'invalid anchor count or repeated prime')
        require(all(p in rows and rows[p]%q==0 and rows[p]%(q*q)!=0 for p in ps),
                'invalid anchor order')
        require(len({norm(p,rows[p],q) for p in ps})==len(ps), 'duplicate anchor direction')
        used.update(ps)
    data=[]
    for p,e in rows.items():
        if p in used:
            continue
        f=factor_int(e)
        t=profile(p,e)
        c=F(t[0],e)
        for q in f:
            if local is not None:
                c *= local(p,e,q)
            elif q in fl and (len(anchors[q])>1 or norm(p,e,q)==norm(anchors[q][0],rows[anchors[q][0]],q)):
                c *= fl[q]
        b=0 if f.keys()<={2,3} else 1 if gcd(e,6)==1 else 2
        saturated3 = e%3==0 and ((p-1)//e)%3!=0
        data.append((b,t,c,saturated3))
    return data

def ceil_weight(x):
    return -(-x.numerator*SCALE//x.denominator)

def build(rows,anchors,budget,*, cases=None, fl=None, local=None, tail_multiplier=F(1), cube=False):
    if fl is None:
        fl=inflation_factors(anchors)
    data=row_profiles(rows,anchors,fl,local)
    divs=(1,2,3,4,6,9,12,18,36)
    tf={g: tail_by_g(fl,g) for g in divs}
    # All primitive coefficient pairs, not just ones in the bounded pool.
    # Remove scalar duplicates: use a canonical pair on each CRT factor.
    def directions(q,a):
        m=q**a
        return [(1,b) for b in range(m)]+[(b,1) for b in range(0,m,q)]
    types=defaultdict(list)
    for g in divs:
        m,n=gcd(g,4),gcd(g,9)
        d2=directions(2,1 if m==2 else 2) if m>1 else [(0,0)]
        d3=directions(3,1 if n==3 else 2) if n>1 else [(0,0)]
        types[g]=[(g,crt(a,c,m,n),crt(b,d,m,n)) for a,b in d2 for c,d in d3]
    if cases is None:
        measures=json.loads(CERTIFICATE.read_text())['weights']
        reps=orbit_representatives(rows)
        require(len(measures)==len(reps), 'missing mod-36 orbit measure')
        cases=zip(reps,measures)
    for rep,w in cases:
        require(len(w)==len(POINTS) and all(type(x) is int and x>=0 for x in w) and sum(w)==D
                and all(allowed(i,rep) for i,x in enumerate(w) if x), 'invalid mod-36 measure')
        @lru_cache(None)
        def mass(t,zero3=False):
            counts=[0]*t[0]
            for s,v in zip(labels(t),w):
                counts[s]+=v
            return F(max(counts[::3] if zero3 else counts),D)
        upper={g: max(g*mass(t) for t in types[g])*tf[g]*tail_multiplier for g in divs}
        tails=[max(upper.values()),upper[1],max(upper.values())]
        pool=[[ceil_weight(z)]*budget for z in tails]
        for b,t,c,saturated3 in data:
            pool[b].append(ceil_weight(c*mass(t,cube and saturated3)))
        prefix=[]
        for vals in pool:
            p=[0]
            for c in sorted(vals,reverse=True)[:budget]:
                p.append(p[-1]+c)
            prefix.append(p)
        yield rep,prefix,tails

def worst(prefix,N):
    A,B,C=prefix
    # Union probability is monotone in the block caps after truncation at one.
    top=(-1,None)
    for i in range(N+1):
        a=min(A[i],SCALE)
        for j in range(N-i+1):
            b=min(B[j],SCALE)
            u=SCALE*(a+b+C[N-i-j])-a*b
            if u>top[0]:
                top=u,(i,j,N-i-j)
    return top


def self_test():
    # Independently enumerate individual choices on a small three-block case.
    from itertools import combinations, product
    w = ((3, 2), (4, 1), (2, 1))
    toy = [tuple(SCALE * sum(a[:k]) // 5 for k in range(3)) for a in w]
    rows = [(b, t) for b, a in enumerate(w) for t in a]
    expected = 0
    for k in range(3):
        for ss in combinations(rows, k):
            a,b,c = [min(5,sum(t for h,t in ss if h==i)) for i in range(3)]
            expected = max(expected, (5*(a+b+c)-a*b)*SCALE**2//25)
    require(worst(toy, 2)[0] == expected, 'allocation enumeration mismatch')

    # Check the tail inequality on every subset of a finite toy support;
    # in particular it includes products of five or more small odd primes.
    primes = (5,7,11,13,17,101,103,107)
    ff = {q:F(q,q-1) for q in primes}
    for g in (1, 36):
        upper = tail_by_g(ff, g)
        for flags in product((0,1), repeat=len(primes)):
            d,c = g,F(1)
            for q,on in zip(primes,flags):
                if on:
                    d,c = d*q,c*ff[q]
            e = d*(CAP//d+1)
            require(e>CAP and c/e<=upper, 'tail support escaped cap')
    # The first crossing can be the unique maximum. Dropping the
    # crossing node itself, rather than just its descendants, fails here.
    crossing = {5:F(5,4), 7:F(7,6), 11:F(11,10), 97:F(97,75)}
    full = F(1, 4*6*10*75)
    require(tail_by_g(crossing, 1) == full, 'first crossing was lost')
    require(all(full>tail_by_g({q:v for q,v in crossing.items() if q!=r}, 1)
                for r in crossing), 'crossing example did not distinguish pruning')
    print('allocation and tail controls passed', flush=True)


def main():
    self_test()
    raw = verify_pool()
    print('5,713 exact prime orders and 35,000 unit gcd residuals verified', flush=True)
    anchors = pick(raw, small_pct=24, large_count=10)
    count = sum(map(len, anchors.values()))
    require((len(anchors), count, max(anchors)) == (1068, 3006, 34883),
            'unexpected deletion schedule')
    print(f'{count} odd anchors across {len(anchors)} coordinates; no peeling', flush=True)
    maxima = []
    for rep, prefixes, tails in build(raw, anchors, 1199):
        raw_bound, allocation = worst(prefixes, 1199)
        b = F(raw_bound, SCALE**2)
        maxima.append(b)
        print(rep, allocation, f'{float(b):.12f}', b,
              'max tail', max(tails), flush=True)
    require(len(maxima)==12 and max(maxima)<1, 'cardinality exclusion failed')
    print('worst', max(maxima), f'{float(max(maxima)):.12f}', flush=True)


if __name__=='__main__':
    main()
