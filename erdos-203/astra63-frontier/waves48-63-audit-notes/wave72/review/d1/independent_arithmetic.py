#!/usr/bin/env python3
"""Recheck exact joint-order charges by divisor enumeration, independently of prior order reduction."""
import argparse
import csv
import hashlib
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

EXPECTED = 'af115f8341cbb0c9097883f286fecd8fe0db6913ade2c67e1659186a2f96f22e'
def need(x, msg):
    if not x:
        raise ValueError(msg)
def divisors(n):
    xs = []
    for d in range(1, isqrt(n)+1):
        if n%d == 0:
            xs.append(d)
            if d*d != n:
                xs.append(n//d)
    return sorted(xs)
def prime(p):
    return p>1 and all(p%d != 0 for d in range(2,isqrt(p)+1))
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('corrected', type=Path)
    args=ap.parse_args()
    need(hashlib.sha256(args.corrected.read_bytes()).hexdigest()==EXPECTED,'incorrect table')
    with args.corrected.open() as f:
        rows=list(csv.DictReader(f, delimiter='\t'))
    need(len(rows)==len({r['L'] for r in rows})==250,'row count')
    cache={}
    n_eq=n_gt=n_div=0
    worst=(Fraction(0),0)
    for row in rows:
        L=int(row['L'])
        h=int(row['G_L_free'])
        ps=[] if h==1 else list(map(int,row['gt1_factors'].split('*')))
        need(len(ps)==len(set(ps))==int(row['gt1_prime_count']) and prod(ps)==h,'factor product')
        n_eq+=h==1
        n_gt+=h>1
        need(row['status']==('FREE_EQ_1' if h==1 else 'FREE_GT_1'),'status')
        charge=Fraction(0)
        for p in ps:
            if p not in cache:
                need(p>5000000 and prime(p),'prime')
                cache[p]=True
            ds=divisors(gcd(L,p-1))
            n_div+=len(ds)
            es=[e for e in ds if pow(2,e,p)==pow(3,e,p)==1]
            need(bool(es),'non-period')
            e=min(es)
            charge+=Fraction(1,e)
        known=Fraction(int(row['known_sum_ceil'])-int(row['saving']),10**12)
        total=known+charge
        need(known==Fraction(row['ksum_exact']) and charge==Fraction(row['free_sum_frac']) and total==Fraction(row['full_bound_frac'])<1 and 1-total==Fraction(row['margin_frac']),'bound')
        worst=max(worst,(total,L))
    print(f'PASS independent divisor enumeration: {len(rows)} rows, {n_eq} EQ1, {n_gt} GT1, {len(cache)} distinct residual primes, {n_div} divisors checked.')
    print(f'Worst total={worst[0]} at L={worst[1]}. Inherited known/savings pinned but not independently derived.')
if __name__=='__main__':
    main()
