#!/usr/bin/env python3
"""Independent Pascal-series reconstruction of W104 Track5, no producer imports."""
import math,json,argparse
from pathlib import Path
from collections import Counter
from functools import lru_cache

def require(flag,msg):
    if not flag: raise ValueError(msg)

@lru_cache(None)
def pascal(n,p):
    if n<0: return ()
    a=[1]
    for _ in range(n):
        a=[(x+y)%p for x,y in zip([0]+a,a+[0])]
    return tuple(a)

def row(n,p,s):
    a=pascal(n,p)
    return a[s] if 0<=s<len(a) else 0

def products(a,b,p):
    res=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): res[i+j]=(res[i+j]+x*y)%p
    return res

def step(n,p,r,b,h,rows,a=(1,1)):
    # h here is the aggregate coefficient history of C D, so split never enters.
    rhs=[]
    for s in rows:
        total=0
        for i in range(len(a)):
            for j in range(len(b)):
                z=r-i-j
                if 0<=z<len(h):
                    total+=a[i]*b[j]*h[z]*row(n-2*z,p,s+2*i)
        rhs.append(-total%p)
    # First two equations determine b and h unless p|r; latter case is
    # rank one on minor rows. Exhaust all aggregate choices in that case.
    if (2*r)%p:
        v=(rhs[1]-(n-2*r)*rhs[0])*pow(2*r,-1,p)%p
        choices=[(v,(rhs[0]-v)%p)]
    else:
        choices=[(v,(rhs[0]-v)%p) for v in range(p)]
    good=[]
    bad0=[]
    for u,v in choices:
        bad=[s for s,y in zip(rows,rhs) if (u*row(n,p,s)+v*row(n-2*r,p,s))%p!=y]
        if not bad: good.append((u,v))
        elif not bad0: bad0=bad
    return good,bad0

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',default='/tmp/w104audit/source/track5_h3_slope_singular_25.json')
    parser.add_argument('--out',default='/tmp/w104audit/review/slope/independent_slope.json')
    args=parser.parse_args()
    producer=json.loads(Path(args.input).read_text())
    primes=[q for q in range(5,10001) if all(q%d for d in range(2,math.isqrt(q)+1))]
    hits=[]
    for k in range(2,21):
        for fam,b,n in [('even_balanced',4*k-1,4*k),('odd_balanced',4*k+1,4*k+2)]:
            x=8*3**b+1
            for p in primes:
                if x%p: continue
                minor,_=step(n,p,1,[1],[1],[0,1,2])
                full,bad=step(n,p,1,[1],[1],list(range(n-1)))
                require(bool(minor)==(n%p in {0,1,2,p-1}),('r1 criterion',fam,k,p))
                hits.append(dict(family=fam,k=k,p=p,N=n,r1_minor=minor,r1_full=full,r1_full_first_bad=bad[0] if bad else None,r1_full_bad_count=len(bad)))
    select=[h for h in hits if h['r1_minor']]
    pmap={(h['family'],h['k'],h['p']):h for h in producer['consistent_25_audit']}
    comparisons=Counter()
    for hit in select:
        fam,k,p,n=(hit[x] for x in ('family','k','p','N'))
        ref=pmap[(fam,k,p)]
        limit=min(k,5)
        # Enumerate all possible aggregate histories; only the final rank drop changes
        # multiplicity, and every aggregate history has the representative C=aggregate, D=1.
        paths=[([1],[1])]
        minor_counts=[]
        for r in range(1,limit+1):
            paths=[(b+[u],h+[v]) for b,h in paths for u,v in step(n,p,r,b,h,[0,1,2])[0]]
            minor_counts.append(len(paths))
        hit['minor_aggregate_history_counts']=minor_counts
        b1,h1=hit['r1_minor'][0]
        paths_full=[([1],[1])]
        for r in range(1,limit+1):
            paths_full=[(b+[u],h+[v]) for b,h in paths_full for u,v in step(n,p,r,b,h,list(range(n-2*r+1)))[0]]
        hit['full_aggregate_histories']=paths_full
        good2=step(n,p,2,[1,b1],[1,h1],[0,1,2])[0][0]
        # Compare enumeration of arbitrary first-coefficient splits using exact multiplication.
        for t in range(p):
            c=[1,(h1-t)%p,0]; d=[1,t,0]
            cd=products(c,d,p)
            # known c1*d1 plus proposed c2+d2 equals aggregate h2.
            s2=(good2[1]-cd[2])%p
            require((cd[2]+s2)%p==good2[1],('split',fam,k,p,t))
            comparisons['minor_r2_splits']+=1
        require(bool(paths)==ref['minor_3row_classification'].startswith('SURVIVES'),('minor',fam,k,p))
        require(bool(paths_full)==ref['full_row_classification'].startswith('SURVIVES'),('full',fam,k,p))
        require(hit['r1_full_first_bad']==ref['full_row_steps'][0]['first_bad_s'],('bad row',fam,k,p))
        require(hit['r1_full_bad_count']==ref['full_row_steps'][0]['bad_row_count'],('bad count',fam,k,p))
        comparisons['consistent_rows']+=1
    result=dict(status='PASS',primes=len(primes),family_pairs=len(primes)*38,slope_hits=len(hits),unique_slope_primes=len({h['p'] for h in hits}),minor_consistent=len(select),minor_inconsistent=len(hits)-len(select),full_r1_survivors=sum(bool(h['r1_full']) for h in hits),minor_allstep_survivors=sum(bool(h['minor_aggregate_history_counts'][-1]) for h in select),full_allstep_survivors=sum(bool(h['full_aggregate_histories']) for h in select),comparisons=dict(comparisons),consistent_cases=select)
    Path(args.out).write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='consistent_cases'})
if __name__=='__main__': main()
