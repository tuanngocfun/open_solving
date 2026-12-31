"""Exact disjoint-block and 3-bag proof pilot; argument is immutable W98 source directory."""
import functools,itertools,json,math,sys
sys.path.insert(0,sys.argv[1])
import w98_m1_arithmetic_freeze as m1
import w98_compact_amo_binder as binder

def evaluate(L, points):
    records=m1.build_frozen_arithmetic(L)['prime_records']
    primes=[r['p'] for r in records]
    g=math.gcd(2**L-1,3**L-1)
    if math.prod(r['p']**r['valuation'] for r in records)!=g: raise ValueError('incomplete factorization')
    for p in primes:
        if any(p%q==0 for q in range(2,math.isqrt(p)+1)): raise ValueError('composite')
    bins={}
    for p in primes:
        row={}
        for i,(a,b) in enumerate(points):
            r=(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p
            row[r]=row.get(r,0)|(1<<i)
        bins[p]=list(set(row.values())|{0})
    h={p:max(x.bit_count() for x in bins[p]) for p in primes}
    selected=primes[:12]
    scores={}
    improvement=[]
    states=0
    for k in (1,2,3):
        for group in itertools.combinations(selected,k):
            mx=-1
            minima=[10**9]*3
            for masks in itertools.product(*(bins[p] for p in group)):
                states+=1
                union=0
                for m in masks: union |= m
                mx=max(mx,union.bit_count())
                if k==3:
                    D=sum(h[p]-m.bit_count() for p,m in zip(group,masks))
                    e=[(masks[i]&masks[j]).bit_count() for i,j in ((0,1),(0,2),(1,2))]
                    for j in range(3): minima[j]=min(minima[j],D+sum(e)-e[j])
            saving=sum(h[p] for p in group)-mx
            scores[group]=saving
            if k==3 and saving>max(minima): improvement.append({'group':group,'exact':saving,'best_tree':max(minima)})
    def best(cap):
        @functools.lru_cache(None)
        def dp(rem):
            if not rem:return (0,())
            p,*rest=rem
            opts=[]
            for k in range(min(cap-1,len(rest))+1):
                for others in itertools.combinations(rest,k):
                    group=(p,)+others
                    left=tuple(q for q in rest if q not in others)
                    val,blocks=dp(left)
                    opts.append((val+scores[group],(group,)+blocks))
            return max(opts)
        return dp(tuple(selected))
    H=sum(h.values())
    pair,groups2=best(2)
    triple,groups3=best(3)
    return {'L':L,'n':len(points),'prime_count':len(primes),'H':H,'budget':H-len(points),'selected':selected,'assignments':states,'pair_saving':pair,'pair_blocks':groups2,'triple_saving':triple,'triple_blocks':groups3,'strict_improvements_vs_best_tree_in_triple':improvement,'union_ub':H-triple,'strict':H-triple<len(points)}

def grid(n):
    side=math.isqrt(n)+1
    return [(i//side,i%side) for i in range(n)]
print(json.dumps([evaluate(36,binder.VERIFIED_MINIMAL_UNSAT_CORES[36]),evaluate(55440,grid(100)),evaluate(65520,grid(100))],indent=2))
