#!/usr/bin/env python3
"""Independent arithmetic verifier of a fixed-format joint-order census ledger."""
from argparse import ArgumentParser
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import json

CASES = ((10004400, 1000, 46), (10208880, 1000, 74),
         (10462320, 500, 62), (10462320, 1000, 74))


def need(b, s):
    if not b:
        raise ValueError(s)


def order(a, p):
    y=1
    for k in range(1, p):
        y=(y*a)%p
        if y==1:
            return k
    raise ValueError(f"could not establish order: {p}")


def verify(j):
    cap=j['cap']
    need(type(cap) is int and cap>0, 'cap')
    records=j['gcd_records']
    need(len(records)==cap, 'records incomplete')
    support=set()
    for e,row in enumerate(records, 1):
        need(type(row['e']) is int and row['e']==e, 'period mismatch')
        g=gcd(2**e-1,3**e-1)
        need(row['gcd']==str(g), 'gcd mismatch')
        f=row['factors']
        need(all(type(p) is int and p>=5 and type(v) is int and v>=1 for p,v in f),'factor encoding')
        need(len({p for p,_ in f})==len(f),'duplicate factor')
        need(prod(p**v for p,v in f)==g, 'product mismatch')
        for p,_ in f:
            if p not in support:
                need(all(p%d!=0 for d in range(2,isqrt(p)+1)), 'nonprime')
                support.add(p)
    exact=sorted(((p,lcm(order(2,p),order(3,p))) for p in support),key=lambda z:(z[1],z[0]))
    need(all(e<=cap for _,e in exact), 'outside cap')
    need(j['support']==[list(x) for x in exact],'joint-order mismatch')
    need(j['prime_count']==j['primality_trial_verified']==j['exact_order_minimality_verified']==len(exact),'count mismatch')
    need(j['gcd_factorizations_verified']==j['gcd_support_strip_verified']==cap,'gcd count mismatch')
    need(j['max_prime']==max(support,default=None),'max mismatch')
    for R, (L,q,K) in zip(j['cases'],CASES, strict=True):
        need((R['L'],R['q_min_strict'],R['K_threshold'])==(L,q,K),'case mismatch')
        ext=[(p,e) for p,e in exact if p>q and L%e!=0]
        c=ext[K][1] if len(ext)>K else None
        s=c-1 if c is not None else cap
        safe=[list(x) for x in ext if x[1]<=s]
        need(R['first_crossing']==c and R['last_safe_cap']==s,'threshold mismatch')
        need(R['safe_external_count']==len(safe) and R['safe_external']==safe,'safe support mismatch')
        need(R['at_crossing_count']==(sum(e<=c for p,e in ext) if c is not None else None),'crossing count mismatch')
        need(R['at_crossing_new_primes']==([list(x) for x in ext if x[1]==c] if c is not None else []),'crossing support mismatch')
        need(R['at_input_cap_count']==len(ext),'current count mismatch')
    need(len(j['cases'])==len(CASES),'cases incomplete')
    for row in j['summary']:
        M=row['M']; need(type(M) is int and 1<=M<=cap,'bad summary cap')
        need(row['prime_count']==sum(e<=M for p,e in exact),'summary global count mismatch')
        need(row['external_counts']==[sum(e<=M and p>q and L%e!=0 for p,e in exact) for L,q,K in CASES],'summary external count mismatch')
    return {'status':'PASS','cap':cap,'gcd_factor_products':len(records),'direct_trial_prime_and_order_checks':len(exact),'cases':len(CASES)}


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('ledger',type=Path,nargs='?',default=Path(__file__).with_name('exact_joint_order.json'))
    args=ap.parse_args()
    print(json.dumps(verify(json.loads(args.ledger.read_text())),sort_keys=True))


if __name__=='__main__':
    main()
