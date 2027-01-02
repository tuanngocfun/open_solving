"""Exact replay of a fused mod-36 measure on the complete 53-smooth pure pool.

Only --generate uses SciPy, to propose weights. Verification uses integers
and fractions and does not rely on LP optimality or its floating bounds.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path
import json

from screen_smooth_53 import census, extract_slope, require
from verify_smooth_43_exclusion import factor_int, is_prime_exact

CERTIFICATE = Path(__file__).resolve().parents[1] / 'data' / 'smooth53_mod36.json'
SCHEDULE = {5:1, 7:2, 11:3, 13:3, 17:5, 19:4, 23:4, 29:8, 31:4,
            37:9, 41:12, 43:14, 47:13, 53:12}
FIXED = {5:(4,1,3), 7:(6,2,1), 13:(12,1,4), 19:(18,1,13)}
POINTS = tuple(product(range(36), repeat=2))
D = 10**9


def norm(p, e, q):
    return extract_slope(p, e, q, 1)


def choose_anchors(rows):
    remaining = sorted((e,p) for p,e in rows.items() if p not in FIXED)
    anchors = {}
    for q, count in reversed(tuple(SCHEDULE.items())):
        selected, directions = [], set()
        for e,p in remaining:
            if e%q or e%(q*q)==0:
                continue
            direction = norm(p,e,q)
            if direction not in directions:
                directions.add(direction)
                selected.append(p)
                if len(selected)==count:
                    break
        require(len(selected)==count, f'q={q}: insufficient distinct directions')
        anchors[q] = selected
        remaining = [(e,p) for e,p in remaining if p not in selected]
    return anchors


def form(t, xy):
    d,a,b = t
    x,y = xy
    return (a*x+b*y)%d


def orbit_representatives(rows):
    require(all(rows[p]==t[0] for p,t in FIXED.items()), 'fixed anchor order mismatch')
    # Check the declared character against actual residues, not a slope convention.
    for p,t in FIXED.items():
        forward, reverse = {}, {}
        for x,y in POINTS:
            c,r = form(t,(x,y)), pow(2,x,p)*pow(3,y,p)%p
            require(forward.setdefault(c,r)==r and reverse.setdefault(r,c)==c, 'anchor character mismatch')
        require(len(forward)==t[0], 'anchor character not onto')
    shifts = [tuple(form(t,xy) for t in FIXED.values()) for xy in POINTS]
    require(len({s[:2] for s in shifts})==24, 'first two anchors not normalizable')
    require(sum(s[:2]==(0,0) for s in shifts)==54, 'the stabilizer has changed')
    H = {(s[2],s[3]) for s in shifts if s[:2]==(0,0)}
    todo = set(product(range(12),range(18)))
    reps = []
    while todo:
        a,b = min(todo)
        orbit = {((a+c)%12,(b+d)%18) for c,d in H}
        require(len(orbit)==18 and orbit<=todo,'invalid orbit partition')
        todo.difference_update(orbit)
        reps.append((0,0,a,b))
    require(len(reps)==12, 'incomplete orbit coverage')
    return reps


def crt(a,b,m,n):
    return a if n==1 else a+m*((b-a)*pow(m,-1,n)%n)


def profile(p,e):
    m = gcd(4,e)
    n = gcd(9,e)
    a,b = extract_slope(p,e,2,1 if m==2 else 2) if m>1 else (0,0)
    c,d = extract_slope(p,e,3,1 if n==3 else 2) if n>1 else (0,0)
    return (m*n,crt(a,c,m,n),crt(b,d,m,n))


def coefficients(rows, anchors):
    killed = set(FIXED)
    for q,ps in anchors.items():
        require(1<=len(ps)<q and all(p in rows and rows[p]%q==0 and rows[p]%(q*q)!=0 for p in ps),
                'invalid anchor coordinate or exponent')
        require(len({norm(p,rows[p],q) for p in ps})==len(ps), 'duplicate direction')
        require(not killed.intersection(ps), 'prime assigned to multiple anchor groups')
        killed.update(ps)
    out = [defaultdict(F) for _ in range(3)]
    for p,e in rows.items():
        if p in killed:
            continue
        t = profile(p,e)
        coef = F(t[0],e)
        for q,ps in anchors.items():
            if e%q==0 and (len(ps)>1 or norm(p,e,q)==norm(ps[0],rows[ps[0]],q)):
                coef *= F(q,q-len(ps)+1 if len(ps)>1 else q-1)
        # Classification uses the full order, not just the visible mod-36 factor.
        v = e
        for q in (2,3):
            while v%q==0:
                v//=q
        group = 0 if v==1 else 1 if gcd(e,6)==1 else 2
        out[group][t] += coef
    return out


@lru_cache(None)
def labels(t):
    return tuple(form(t,xy) for xy in POINTS)


def allowed(i,rep):
    return all(c[i]!=v for c,v in zip((labels(t) for t in FIXED.values()),rep))


def evaluate(groups, rep, weights):
    require(len(weights)==len(POINTS) and all(type(w) is int and w>=0 for w in weights)
            and sum(weights)==D, 'invalid integer probability vector')
    forbidden = tuple(labels(t) for t in FIXED.values())
    require(all(not w or all(c[i]!=v for c,v in zip(forbidden,rep))
                for i,w in enumerate(weights)), 'weight on a deleted coset')
    caps={}
    for t in set().union(*groups):
        counts=[0]*t[0]
        for c,w in zip(labels(t),weights):
            counts[c] += w
        caps[t]=F(max(counts),D)
    A,B,C=(sum((v*caps[t] for t,v in group.items()),F(0)) for group in groups)
    require(A<=1 and B<=1,'independent union bounds require block weights <=1')
    return A+B+C-A*B


def propose(groups,rep):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.optimize import linprog
    const = (1,0,0)
    B = groups[1][const]
    types = sorted(set().union(*groups)-{const})
    pts=[i for i in range(len(POINTS)) if allowed(i,rep)]
    rr=[]; cc=[]; data=[]; n=0
    cost=np.zeros(len(pts)+len(types))
    for j,t in enumerate(types):
        rr.extend(n+labels(t)[i] for i in pts)
        cc.extend(range(len(pts))); data.extend([1]*len(pts))
        rr.extend(range(n,n+t[0])); cc.extend([len(pts)+j]*t[0]); data.extend([-1]*t[0])
        n+=t[0]
        cost[len(pts)+j]=float((1-B)*groups[0].get(t,0)+groups[2].get(t,0))
    hi=linprog(cost,A_ub=coo_matrix((data,(rr,cc)),shape=(n,len(cost))).tocsr(),
               b_ub=np.zeros(n),A_eq=[np.r_[np.ones(len(pts)),np.zeros(len(types))]],
               b_eq=[1],bounds=(0,1),method='highs')
    require(hi.success, f'LP failed: {hi.message}')
    raw=np.maximum(0, hi.x[:len(pts)]);raw=raw*(D/raw.sum())
    mass=[0]*len(POINTS)
    for i,value in zip(pts,raw):
        mass[i]=int(value)
    tail=D-sum(mass)
    require(0<=tail<=len(pts),'bad rounding deficit')
    for _,i in sorted(((v-int(v),i) for i,v in zip(pts,raw)),reverse=True)[:tail]:
        mass[i]+=1
    return mass


def negative_controls(rows, anchors, groups, rep, weights):
    broken = {q:list(ps) for q,ps in anchors.items()}
    q = next(q for q,ps in broken.items() if len(ps)>1)
    broken[q][1] = broken[q][0]
    try:
        coefficients(rows,broken)
    except ValueError as exc:
        require(str(exc)=='duplicate direction','anchor mutation reached wrong gate')
    else:
        raise ValueError('duplicate-direction mutation accepted')
    src = next(i for i,w in enumerate(weights) if w)
    dst = next(i for i in range(len(POINTS)) if not allowed(i,rep))
    damaged = list(weights)
    damaged[src]-=1
    damaged[dst]+=1
    try:
        evaluate(groups,rep,damaged)
    except ValueError as exc:
        require(str(exc)=='weight on a deleted coset','weight mutation reached wrong gate')
    else:
        raise ValueError('forbidden-mass mutation accepted')
    print('negative controls: duplicate anchor direction and one unit of forbidden mass rejected')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--generate',action='store_true')
    ap.add_argument('--full',action='store_true',help='recheck all 10,503 gcd indices')
    args=ap.parse_args()
    report,rows=census(args.full,return_rows=True)
    for p,e in rows.items():
        fs=factor_int(e)
        require(p>3 and is_prime_exact(p) and 1<=e<=100_000 and all(q<=53 for q in fs),
                f'invalid prime/order at {p}')
        require(pow(2,e,p)==pow(3,e,p)==1 and
                all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in fs),
                f'joint order failed at {p}')
    reps=orbit_representatives(rows)
    if args.generate:
        anchors=choose_anchors(rows)
    else:
        cert=json.loads(CERTIFICATE.read_text())
        require(cert['pool_digest']==report['all_rows_digest'],'pool digest mismatch')
        anchors={int(q):ps for q,ps in cert['anchors'].items()}
    require({q:len(ps) for q,ps in anchors.items()}==SCHEDULE,'anchor schedule mismatch')
    groups=coefficients(rows,anchors)
    results=[]; weights=[]
    for k, rep in enumerate(reps):
        w = propose(groups,rep) if args.generate else cert['weights'][k]
        value=evaluate(groups,rep,w)
        results.append(value);weights.append(w)
        print(rep, f'{float(value):.12f}', value, flush=True)
    negative_controls(rows,anchors,groups,reps[0],weights[0])
    top=max(results)
    print('worst=',top, float(top), 'escape >=', float(1-top), flush=True)
    require(top<1,'no strict exclusion obtained')
    if args.generate:
        CERTIFICATE.write_text(json.dumps({'pool_digest':report['all_rows_digest'],'anchors':anchors,
                                           'weights':weights},separators=(',',':'))+'\n')
    else:
        require(len(cert['weights'])==12, 'wrong number of orbit weight vectors')


if __name__=='__main__':
    main()
