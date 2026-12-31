#!/usr/bin/env python3
"""Independent mathematical audit: run with PYTHONPATH pointing to the W98 source."""
import copy,itertools,json,math,random
import w98_forest_overlap_dp as f
import w98_compact_amo_binder as b

def check(c):
    if not c: raise RuntimeError("independent check failed")

def brute(primes,edges,bins,h):
    best=None; max_union=0; combos=0
    for sel in itertools.product(*(bins[p].values() for p in primes)):
        m=dict(zip(primes,sel)); union=0
        for v in sel: union|=v
        cost=sum(h[p]-m[p].bit_count() for p in primes)+sum((m[p]&m[q]).bit_count() for p,q in edges)
        best=cost if best is None else min(best,cost)
        max_union=max(max_union,union.bit_count()); combos+=1
        check(union.bit_count()<=sum(h.values())-cost)
    return best,max_union,combos

rng=random.Random(9817); combos=0
for _ in range(250):
    primes=list(range(1,rng.randint(1,5)+1)); n=rng.randint(1,10)
    edges=[(p,rng.randrange(1,p)) for p in primes[1:] if rng.random()<.75]
    bins={}
    for p in primes:
        bins[p]={"EMPTY":0}
        for i in range(n):
            k=str(rng.randint(1,4)); bins[p][k]=bins[p].get(k,0)|(1<<i)
    h={p:max(v.bit_count() for v in bins[p].values()) for p in primes}
    best,maximum,c=brute(primes,edges,bins,h);combos+=c
    d=f.solve_forest_overlap_dp(primes,edges,bins,h,n)
    check(d['min_cost']==best and d['union_upper_bound']==sum(h.values())-best and maximum<=d['union_upper_bound'])
pts=b.VERIFIED_MINIMAL_UNSAT_CORES[36]
G=math.gcd(2**36-1,3**36-1);rem=G;primes=[]
for p in range(2,math.isqrt(G)+1):
    if rem%p==0:
        primes.append(p)
        while rem%p==0:rem//=p
    if rem==1:break
if rem>1:primes.append(rem)
bins={}
for p in primes:
    bins[p]={'EMPTY':0}
    for i,(a,c) in enumerate(pts):
        k=str(next(r for r in range(p) if (r*pow(2,a,p)*pow(3,c,p)+1)%p==0))
        bins[p][k]=bins[p].get(k,0)|(1<<i)
h={p:max(v.bit_count() for v in bins[p].values()) for p in primes}
best,maximum,lc=brute(primes,[(5,7)],bins,h)
cert=f.build_forest_overlap_certificate(36,pts,[(5,7)])
check(f.verify_forest_overlap_certificate(cert)[0] and best==1 and sum(h.values())==len(pts)==9 and maximum==8)
# Integrity of mathematical output: the scope and bound summary should match regeneration.
changed=[]
for field,value in [('union_upper_bound',0),('H',0),('n',999),('status','INCONCLUSIVE'),('witness',{}),('strict_unsat',False)]:
    c=copy.deepcopy(cert); c[field]=value
    # A checksum certifies serialization, not correctness of a mathematical claim.
    c['cert_sha256']=b.sha256_json({k:v for k,v in c.items() if k!='cert_sha256'})
    if f.verify_forest_overlap_certificate(c)[0]:changed.append(field)
print(json.dumps({'random_cases':250,'brute_choices':combos,'L36':{'G':G,'primes':primes,'h':h,'choices':lc,'min_cost':best,'max_union':maximum},'summary_fields_not_compared':changed},indent=2))
