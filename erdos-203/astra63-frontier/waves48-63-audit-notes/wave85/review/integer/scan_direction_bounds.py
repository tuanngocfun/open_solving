#!/usr/bin/env python3
"""Exact per-fiber averaged upper bounds; not global covered-fraction bounds."""
import argparse
from fractions import Fraction as F
from pathlib import Path
from math import prod
from collections import defaultdict
from verify_integer_peer import primes, joint, req
import json

def direction(q,p,e):
    a,b=(pow(x,e//q,p) for x in (2,3))
    req((a,b)!=(1,1),('invalid nontrivial character',p,e,q))
    if a==1:
        return 0,1
    return 1,next(i for i in range(q) if pow(a,i,p)==b)

def scan(L,factors):
    M=sum(F(1,e) for p,e,v in factors)
    candidates=[]
    for q in primes(L):
        groups=defaultdict(list)
        for p,e,v in factors:
            if e%q==0:
                groups[direction(q,p,e)].append((p,e))
        for d,rs in groups.items():
            ordered=sorted(rs,key=lambda pe:(pe[1],pe[0]))
            W=sum(F(1,e) for p,e in rs)
            removed=F(0)
            for k in range(1,min(q-1,len(rs))+1):
                p,e=ordered[k-1]
                removed+=F(1,e)
                ub=M-W+F(q,q-k)*(W-removed)
                candidates.append((ub,q,d,k,[a for a,b in ordered[:k]]))
    req(candidates,'no directions')
    best=min(candidates)
    ub,q,d,k,removed=best
    q2=min((r for r in candidates if r[1]==2),default=None)
    return dict(L=L,total_additive_mass=str(M),best_fiber_average_ub=str(ub),q=q,direction=d,k=k,
                selected_primes=removed,obstruction=(ub<1),q2_best_fiber_average_ub=str(q2[0]) if q2 else None,
                q2_obstruction=(q2[0]<1) if q2 else False,candidate_count=len(candidates))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--extra-json',type=Path)
    ap.add_argument('--extra-gcd',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    j=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave84/review/ge100/independent.json'
    d=json.loads(j.read_text())
    rows=[]
    for r in d['certified_rows']+d['promoted_full_G']:
        fac=list(r['factors']); L=r['L']
        for e,h,v in r['bins']:
            p=int(h,16)
            if v!=1:
                raise ValueError('residual bin is not a single prime')
            req([p,e,1] in fac,'residual bin absent from complete factors')
        req(len({p for p,e,v in fac})==len(fac),'duplicates')
        req(prod(p**v for p,e,v in fac)==int(r['gcd_hex'],16),'incomplete factorization')
        req(all(joint(p)==e and L%e==0 for p,e,v in fac),'incorrect order')
        s=scan(L,fac)
        s.update(provenance='pinned_wave84_complete_gcd_and_prime_bins',prior_pair_upper_bound=r['ap_upper_bound'])
        rows.append(s)
    if a.extra_json:
        extra=json.loads(a.extra_json.read_text())['rows']
        hashes={int(line.split()[0]):int(line.split()[1],16) for line in a.extra_gcd.read_text().splitlines()}
        for r in extra:
            L=r['L']
            fac=[[p,joint(p),v] for p,v in r['known_prime_valuations']]
            if r['residual']>1:
                fac.append([r['residual'],r['residual_order'],1])
            req(len({p for p,e,v in fac})==len(fac),'duplicates')
            req(prod(p**v for p,e,v in fac)==hashes[L],'incomplete factorization')
            req(all(joint(p)==e and L%e==0 for p,e,v in fac),'incorrect order')
            s=scan(L,fac)
            s.update(provenance='wave85_verified_complete_gcd',prior_pair_upper_bound=r.get('bound'))
            rows.append(s)
    req(len({r['L'] for r in rows})==len(rows),'period collision')
    out=dict(status='PASS',complete_periods=len(rows),certified_obstructions=sum(r['obstruction'] for r in rows),
             q2_obstructions=sum(r['q2_obstruction'] for r in rows),
             smaller_numeric_fiber_upper_bound=sum(F(r['best_fiber_average_ub'])<F(r['prior_pair_upper_bound']) for r in rows if r['prior_pair_upper_bound']),
             new_exclusions=0,rows=rows)
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='rows'})
if __name__=='__main__':
    main()
