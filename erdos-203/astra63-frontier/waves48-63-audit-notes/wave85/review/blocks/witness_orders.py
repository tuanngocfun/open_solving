#!/usr/bin/env python3
"""Trial-primality and exact order checks for every distinct witness prime/order."""
import argparse, json, math
from independent_blocks import factors, valid_group, saving, need
from fractions import Fraction as F

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--independent',required=True)
    ap.add_argument('--live',required=True)
    a=ap.parse_args()
    independent=json.load(open(a.independent))
    live=json.load(open(a.live))
    records=[([(r['L'],r['witness']) for r in independent['exact_pack_flips']],102), ([(r['L'],r['witness_blocks']) for r in live['checks']['part_b_disjoint_blocks']['flipped_targets']],101)]
    pair_set=set()
    checks=0
    for rows,expected in records:
        need(len(rows)==expected and len(set(L for L,_ in rows))==expected,'row count')
        for L,blocks in rows:
            used=set()
            for block in blocks:
                ps,es=block['primes'],block['orders'];items=tuple(zip(ps,es))
                need(len(ps)==len(es) and 2<=len(ps)<=4 and len(set(ps))==len(ps),'shape')
                need(not used&set(ps),'overlap');used.update(ps)
                need(all(L%e==0 for _,e in items) and valid_group(items),'rank/order')
                need(saving(items)==F(block['saving']),'saving')
                pair_set.update(items);checks+=1
    for p,e in pair_set:
        need(p>=5 and all(p%d for d in range(2,math.isqrt(p)+1)),'primality')
        need((p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1,'order divides e')
        need(all(pow(2,e//ell,p)!=1 or pow(3,e//ell,p)!=1 for ell in factors(e)),'nonminimal joint order')
    print(json.dumps({'status':'PASS','rows':sum(len(rows) for rows,_ in records),'distinct_witness_prime_order_pairs':len(pair_set),'group_checks':checks},separators=(',',':')))
if __name__=='__main__':main()
