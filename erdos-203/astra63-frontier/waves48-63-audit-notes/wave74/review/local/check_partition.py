#!/usr/bin/env python3
"""Independent direct coefficient and geometry classification of pinned 511 roots."""
import argparse
from collections import Counter
from math import comb
import json
from pathlib import Path
import hashlib

def need(c,msg):
    if not c: raise ValueError(msg)

def main():
    a=argparse.ArgumentParser()
    a.add_argument('repo',type=Path)
    args=a.parse_args()
    base=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    p=base/'wave67/review/derived-ecpp/historical_cache_w66.json'
    need(hashlib.sha256(p.read_bytes()).hexdigest()=='b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd','cache pin')
    hist=json.loads(p.read_text())['tested']
    source=base/'wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl'
    ledger=[json.loads(l) for l in source.read_text().splitlines()]
    need([r['row'] for r in ledger]==list(range(1,49)),'row order')
    lkeys=[(r['row'],tuple(r['tup']),int(q),m) for r in ledger for q,roots in r['roots'].items() for m in roots]
    hkeys=[(i,tuple(t),q,m) for i,t,q,m,*_ in hist]
    need(len(lkeys)==len(set(lkeys))==len(hkeys)==len(set(hkeys))==511,'duplicate or missing incidences')
    need(set(lkeys)==set(hkeys),'ledger-cache bijection')
    counts=Counter()
    survivors=set()
    for ridx,tup,q,m in hkeys:
        a,b,c,d=tup
        need(c+d==a+b-2 and min(tup)>0 and 1<m<q-1,'invalid geometry tuple')
        if max(tup)>q: k='SIZE_EXCEEDS_Q'
        elif c==q or d==q: k='TRIVIAL_FULL_DIAG_SCOPE'
        elif a==q or b==q: k='FULL_AXIS_CD_EXCL'
        elif c==q-1 or d==q-1: k='NEAR_FULL_DIAG_EXCL'
        else:
            k0=sum(comb(c,b-1-j)*comb(d,j)*pow(m,j,q) for j in range(max(0,b-1-c),min(b-1,d)+1))%q
            k='K0_NONZERO_EXCL' if k0 else 'SURVIVES_GEOM_AND_K0'
            if not k0: survivors.add((ridx,tup,q,m))
        counts[k]+=1
    need(counts=={'SIZE_EXCEEDS_Q':77,'TRIVIAL_FULL_DIAG_SCOPE':12,'FULL_AXIS_CD_EXCL':9,'NEAR_FULL_DIAG_EXCL':6,'K0_NONZERO_EXCL':397,'SURVIVES_GEOM_AND_K0':10},'partition mismatch')
    print('PASS',dict(sorted(counts.items())))
    s=base/'wave67/source/01_h3_reciprocal_9_candidates/h3_all10_reciprocal_summary.json'
    candidates=json.loads(s.read_text())['candidates']
    actual={(r['row'],tuple(r['tuple']),r['q'],r['m']):r for r in candidates}
    need(set(actual)==survivors,'Wave67 residual set mismatch')
    for key in sorted(survivors):
        r=actual[key]
        n=r['full_normalized_covers']
        print(key,'W67 covers=',n)
        if n:
            aa,bb,cc,dd=map(set,r['sample_cover'])
            q,m=r['q'],r['m']
            need(tuple(map(len,(aa,bb,cc,dd)))==key[1],'witness sizes')
            need(all(sum(S)%q==0 for S in (aa,bb,cc,dd)),'not centered')
            need(all((x+y)%q in cc or (x+m*y)%q in dd for x in aa for y in bb),'bad witness')
    need(sum(r['full_normalized_covers'] for r in candidates)==552 and sum(r['full_normalized_covers']>0 for r in candidates)==5,'W67 count mismatch')
    print('PASS: all ten W74 geometric/K0 survivors equal W67 residual candidates; W67 classified 5 eliminated / 5 surviving, 552 covers. Positive witness samples directly checked.')
if __name__=='__main__':main()
