import itertools, math, json
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
census=dict(json.loads(Path('/tmp/w106/input/data/census_35000.json').read_text())['support'])
def fac(n):
    d=2
    while d*d<=n:
        if n%d==0:
            v=1
            while n%d==0:n//=d;v*=d
            yield d,v
        d+=1
    if n>1:yield n,n
def complete(cap):
    pool={p:e for p,e in census.items() if e<=cap}
    for p,e in pool.items():
        if list(fac(p))!=[(p,p)]: raise ValueError(('prime',p))
        if pow(2,e,p)!=1 or pow(3,e,p)!=1: raise ValueError(('order',p,e))
        for q,v in fac(e):
            if pow(2,e//q,p)==pow(3,e//q,p)==1:raise ValueError(('minimal',p,e))
    for k in range(1,cap+1):
        g=math.gcd((1<<k)-1,3**k-1)
        for p,e in pool.items():
            if k%e==0:
                if g%p:raise ValueError(('missing',k,p))
                while g%p==0:g//=p
        if g!=1:raise ValueError(('extra',k,g))
    return pool
def solve(pool,cap,pivots):
    rem={p:e for p,e in pool.items() if e<=cap}
    steps=[]
    while True:
        tab=defaultdict(list)
        for p,e in rem.items():
            for q,v in fac(e):tab[q].append((p,v))
        opts=[(len(a),q,a) for q,a in tab.items() if sum(Fraction(1,v) for p,v in a)<1]
        if not opts:break
        _,q,a=max(opts)
        steps.append(q)
        for p,v in a:rem.pop(p)
    m=60
    es=[rem[p] for p in pivots]
    if any(math.gcd(e,m)!=1 for e in es) or any(math.gcd(a,b)!=1 for a,b in itertools.combinations(es,2)):raise ValueError('bad pivots')
    center=[5,7,11,13]
    if any(m%rem[p] for p in center):raise ValueError('bad center')
    mats={}
    for p,e in rem.items():
        d=math.gcd(m,e); ex=e//d
        fs=defaultdict(int)
        # independent quotient via character of original residues
        for x in range(m):
            for y in range(m):
                key=pow(pow(2,x,p)*pow(3,y,p)%p,ex,p)
                fs[key]|=1<<(x*m+y)
        if len(fs)!=d:raise ValueError(('fibers',p,len(fs),d))
        mats[p]=list(fs.values())
    rate=1-math.prod(Fraction(e-1,e) for e in es)
    weights={p:Fraction(math.gcd(m,e),e)*math.prod(Fraction(ep-1,ep) for ep in es if math.gcd(e,ep)==1) for p,e in rem.items() if p not in center+pivots}
    denom=math.lcm(rate.denominator,*(w.denominator for w in weights.values()))
    scaled={p:int(w*denom) for p,w in weights.items()}
    full=(1<<(m*m))-1
    best=0; states=0
    for choices in itertools.product(*(mats[p]+[0] for p in center)):
        u=0
        for c in choices:u|=c
        uncovered=full^u
        score=u.bit_count()*denom+uncovered.bit_count()*int(rate*denom)
        for p,w in scaled.items():
            score+=max((uncovered&f).bit_count() for f in mats[p])*w
        best=max(best,score);states+=1
    return {'cap':cap,'pivots':pivots,'pivot_orders':es,'strict_peel_steps':len(steps),'residual':len(rem),'states':states,'bound':str(Fraction(best,m*m*denom))}
if __name__=='__main__':
    pool=complete(1428)
    print('complete exact GCD strip verified',len(pool),flush=True)
    for cap,pivs in [(1359,[23]),(1360,[23]),(1360,[23,239]),(1427,[23,239]),(1428,[23,239])]:
        print(json.dumps(solve(pool,cap,pivs)),flush=True)
