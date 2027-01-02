#!/usr/bin/env python3
"""Independent exact arithmetic and direct-fiber checks for Wave 85 T03."""
import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, lcm, isqrt, prod
from pathlib import Path
from itertools import product

def req(ok, why):
    if not ok:
        raise ValueError(why)

def primes(n):
    d=2
    while d*d<=n:
        if n%d==0:
            yield d
            while n%d==0:
                n//=d
        d+=1
    if n>1:
        yield n

def order(p,b):
    req(p>3 and all(p%d for d in range(2,isqrt(p)+1)), ('not prime',p))
    e=p-1
    for d in primes(e):
        while e%d==0 and pow(b,e//d,p)==1:
            e//=d
    req(pow(b,e,p)==1 and all(pow(b,e//d,p)!=1 for d in primes(e)),('order',p,b))
    return e

def joint(p):
    return lcm(order(p,2),order(p,3))

def orbit(p,L):
    a=[1]
    b=[1]
    for i in range(1,L):
        a.append(a[-1]*2%p)
        b.append(b[-1]*3%p)
    return a,b

def direct(Q,p):
    e=joint(p)
    L=lcm(e,Q)
    g=gcd(e,Q)
    a,b=orbit(p,L)
    counts=defaultdict(Counter)
    for x,y in product(range(L), repeat=2):
        counts[x%Q,y%Q][a[x]*b[y]%p]+=1
    support=Counter()
    N=(L//Q)**2
    for c in counts.values():
        req(sum(c.values())==N and len(c)==e//g,('wrong sizes',Q,p))
        for r,n in c.items():
            req(F(n,N)==F(g,e),('wrong fiber law',Q,p))
            support[r]+=1
    req(len(counts)==Q**2 and len(support)==e and set(support.values())=={Q**2//g},('wrong support',Q,p))
    return dict(Q=Q,p=p,e=e,g=g,L=L,cells=Q**2,conditional_mass=str(F(g,e)),target_cell_pairs=sum(support.values()))

def mixed(q,B,p):
    e=joint(p)
    L0=lcm(*(joint(b) for b in B))
    k=e//q
    L=lcm(e,L0)
    req(e%q==0 and gcd(q,L0)==1,('invalid assumptions',q,B,p))
    # Test multiple offset combinations, in addition to offset 1.
    tables={b:orbit(b,L) for b in (*B,p)}
    targets=[tuple(sorted({pow(2,i,b) for i in range(joint(b))}|{pow(3,i,b) for i in range(joint(b))})) for b in (*B,p)]
    combos=[tuple(1 for _ in targets),tuple(a[-1] for a in targets),tuple(a[1] for a in targets)]
    summaries=[]
    for vals in combos:
        tbl=defaultdict(lambda:[0,0,0,0])
        for x,y in product(range(L), repeat=2):
            H=[tables[b][0][x]*tables[b][1][y]%b==t for b,t in zip((*B,p),vals)]
            n=tbl[x%q,y%q]
            n[0]+=1
            n[1]+=any(H[:-1])
            n[2]+=H[-1]
            n[3]+=H[-1] and not any(H[:-1])
        U={F(n[1],n[0]) for n in tbl.values()}
        req(len(U)==1,('background not uniform',vals))
        U=U.pop()
        req(U<1,('empty complement',vals))
        req({F(n[2],n[0]) for n in tbl.values()}=={F(0),F(1,k)},('bad projected mass',vals))
        cond={F(n[3],n[0]-n[1]) for n in tbl.values() if n[2]}
        req(all(v<=min(F(1),F(1,k)/(1-U)) for v in cond),('exceeds general bound',vals))
        if gcd(k,L0)==1:
            req(cond=={F(1,k)},('coprime violation',vals))
        summaries.append(dict(targets=vals,U=str(U),conditional=sorted(map(str,cond))))
    return dict(q=q,B=B,p=p,L0=L0,k=k,L=L,coprime=gcd(k,L0)==1,offset_checks=summaries)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--full-gcd',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    x=ap.parse_args()
    j=x.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave84/review/ge100/independent.json'
    rows=json.loads(j.read_text())['certified_rows']; L=10057320
    rr=[r for r in rows if r['L']==L]
    req(len(rr)==1,'row missing or duplicate')
    row=rr[0]
    g=int(row['gcd_hex'],16)
    req(row['residual_hex']=='0x1','residual not one')
    if x.full_gcd:
        words=x.full_gcd.read_text().split()
        req(len(words)==2 and int(words[0])==L and int(words[1],16)==g,'full direct GMP mismatch')
    fac=row['factors']
    req(len(fac)==len({p for p,e,v in fac})==73,'factor duplicates or count')
    req(all(v>0 and L%e==0 and joint(p)==e for p,e,v in fac),'joint order or exponent')
    req(prod(p**v for p,e,v in fac)==g,'factor product mismatch')
    M=sum(F(1,e) for p,e,v in fac)
    req(M==F(row['mass'])==F(47893,47892),'mass')
    groups=defaultdict(list)
    odd=F(0)
    for p,e,v in fac:
        if e%2:
            odd+=F(1,e)
            continue
        # In the order-e cyclic subgroup, the quadratic character is a primitive
        # order-2 character independent of choice of generator.
        d=tuple(int(pow(b,e//2,p)!=1) for b in (2,3))
        req(d!=(0,0),'trivial character')
        groups[d].append((p,e))
    out_groups=[]
    for d,rs in sorted(groups.items()):
        W=sum(F(1,e) for p,e in rs)
        p0,e0=min(rs,key=lambda t:t[1])
        gap=F(2,e0)-W
        opposite_avg_ub=M-gap
        out_groups.append(dict(direction=d,primes=len(rs),sum_1_over_e=str(W),max_prime=p0,max_e=e0,
                        forced_gap=str(gap),opposite_pair_average_ub=str(opposite_avg_ub),infeasible=opposite_avg_ub<1))
    req(any(r['infeasible'] for r in out_groups),'no analytic contradiction')
    sample=[(6,p) for p in (7,13,5,11,601,6553,23,71)]+[(15,p) for p in (31,601,7,11,71,5,23)]
    # additional composite and prime-power moduli; direct torus enumeration.
    sample += [(Q,p) for Q in (1,2,4,8,9,10,12,18) for p in (5,7,11,13,23,31)]
    fiber=[direct(Q,p) for Q,p in sample]
    mixed_checks=[mixed(q,B,p) for q,B,p in ((3,[23],7),(3,[5,17],7),(5,[23],31))]
    req(mixed_checks[1]['offset_checks'][0]['conditional']==['7/15'],'counterexample regression')
    out=dict(status='PASS',L=L,prime_count=len(fac),full_gmp_recomputed=bool(x.full_gcd),gcd_bits=g.bit_length(),
             total_additive_mass=str(M),mean_excess=str(M-1),odd_mass=str(odd),directions=out_groups,
             known_overlap_bound=row['exact_bound'],direct_fiber_cases=len(fiber),direct_fiber_cells=sum(t['cells'] for t in fiber),
             direct_fiber_pairs=sum(t['target_cell_pairs'] for t in fiber),fiber_checks=fiber,mixed_checks=mixed_checks)
    x.out.write_text(json.dumps(out,indent=2)+'\n')
    print('PASS',out['L'],out_groups,'direct fibers',len(fiber),'cells',out['direct_fiber_cells'])
if __name__=='__main__':
    main()
