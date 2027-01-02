#!/usr/bin/env python3
"""Independent exact finite fan evaluation using Python arbitrary-precision bitsets.

Only the period, grid count, center primes, and supplied prime list enter
the evaluation. Full factorization completeness is a separate prerequisite.
"""
import argparse
from collections import defaultdict
from itertools import product
import json
from math import isqrt
from pathlib import Path
import time

def require(cond, message):
    if not cond:
        raise ValueError(message)

def grid(n):
    side = isqrt(n) + 1
    return [divmod(i, side) for i in range(n)]

def fibres(points,p):
    groups = defaultdict(int)
    for i,(a,b) in enumerate(points):
        groups[(pow(2,a,p)*pow(3,b,p))%p] |= 1 << i
    return list(groups.values())

def fan(points, primes, centers):
    n = len(points)
    universe = (1 << n)-1
    require(len(set(points))==n,'duplicate points')
    require(len(primes)==len(set(primes)),'duplicate primes')
    require(len(centers)==len(set(centers)) and set(centers)<=set(primes),'invalid centers')
    center_groups = {}
    leaf_lists=[]
    H=0
    singleton_only=0
    for p in primes:
        groups=fibres(points,p)
        require(sum(m.bit_count() for m in groups)==n,'not a partition')
        H += max(m.bit_count() for m in groups)
        if p in centers:
            center_groups[p]=[0]+groups
        elif len(groups)==n:
            singleton_only += 1
        else:
            # Bound pruning is exact: no remainder can exceed full cardinality.
            leaf_lists.append(sorted([(m.bit_count(),m) for m in groups],reverse=True))
    B=-1
    worst_assignments=0
    states=0
    for assignment in product(*(center_groups[p] for p in centers)):
        states += 1
        U=0
        for m in assignment:
            U |= m
        outside=universe^U
        value = U.bit_count() + singleton_only * bool(outside)
        for group in leaf_lists:
            best=0
            for size,mask in group:
                if size<=best:
                    break
                count=(mask&outside).bit_count()
                if count>best:
                    best=count
            value+=best
        if value>B:
            B=value
            worst_assignments=1
        elif value==B:
            worst_assignments+=1
    return {'H':H,'B_direct':B,'min_cost_dp':H-B,'margin':n-B,
            'center_states':states,'maximizing_states':worst_assignments}

def naive(points, primes, centers):
    # Independent small oracle: set fibres, include empty choices, no pruning.
    pools={}
    for p in primes:
        fs=defaultdict(set)
        for i,(a,b) in enumerate(points):
            fs[pow(2,a,p)*pow(3,b,p)%p].add(i)
        pools[p]=[set()]+list(fs.values())
    B=-1
    H=sum(max(map(len,fs)) for fs in pools.values())
    cover_opt=0
    for center_choices in product(*(pools[p] for p in centers)):
        U=set().union(*center_choices)
        value=len(U)+sum(max(len(m-U) for m in pools[p]) for p in primes if p not in centers)
        B=max(B,value)
    for choices in product(*(pools[p] for p in primes)):
        cover_opt=max(cover_opt,len(set().union(*choices)))
    return H,B,cover_opt

def selftest():
    from itertools import combinations
    count=0
    translation_count=0
    for n in range(1,10):
        pts=grid(n)
        for primes in ([5],[5,7],[5,7,11],[5,7,13],[7,11,13]):
            for width in range(len(primes)+1):
                for centers in combinations(primes,width):
                    H,B,actual=naive(pts,primes,centers)
                    f=fan(pts,primes,centers)
                    require((H,B)==(f['H'],f['B_direct']),'oracle mismatch')
                    require(actual<=B,'fan upper bound violated')
                    moved=[(a+1,b+1) for a,b in pts]
                    require(fan(moved,primes,centers)['B_direct']==B,'translated-grid mismatch')
                    translation_count+=1
                    count+=1
    return {'small_oracle_cases':count,'translated_grid_cases':translation_count}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    raw=json.loads(args.input.read_text())
    rows=[]
    seen=set()
    start=time.monotonic()
    tests=selftest()
    print(tests,flush=True)
    for x in raw['certificates']:
        L=x['L']
        n=x['n']
        primes=[a['p'] for a in x['factors']]
        require(type(L) is int and L>11000000 and L not in seen,'cohort violation')
        seen.add(L)
        require(type(n) is int and n>0,'invalid n')
        require(all(type(a) is int and a>=5 for a in primes),'invalid primes')
        require(len(primes)==x['prime_count'] and len(x['centers'])==x['width'],'count mismatch')
        row_start=time.monotonic()
        f=fan(grid(n),primes,x['centers'])
        require(f['margin']>0,'non-strict bound')
        require(x['strict_ok'] is True,'strict flag mismatch')
        require(all(f[key]==x[key] for key in ('B_direct','min_cost_dp','margin')),'certificate mismatch')
        require(f['B_direct']==x['B_from_dp'],'B_from_dp mismatch')
        # Independent direct period-membership check (not pool completeness).
        require(all(pow(2,L,p)==pow(3,L,p)==1 for p in primes),'inconsistent period membership')
        row={'L':L,'n':n,'width':x['width'],'prime_count':len(primes),**f,'elapsed_s':round(time.monotonic()-row_start,4)}
        rows.append(row)
        print(json.dumps(row),flush=True)
        args.output.write_text(json.dumps({'tests':tests,'rows':rows},indent=2)+'\n')
    require(len(rows)==32,'unexpected row count')
    report={'status':'PASS','tests':tests,'verified_count':len(rows),
            'margin_range':[min(x['margin'] for x in rows),max(x['margin'] for x in rows)],
            'center_states_total':sum(x['center_states'] for x in rows),'elapsed_s':round(time.monotonic()-start,3),'rows':rows}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='rows'}),flush=True)

if __name__=='__main__':
    main()
