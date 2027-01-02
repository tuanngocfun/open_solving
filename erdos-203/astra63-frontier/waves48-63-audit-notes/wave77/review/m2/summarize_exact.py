#!/usr/bin/env python3
"""Validate deterministic generated witnesses, cross-check per-key source counts, save compact digest ledger."""
import hashlib,json,sys
from pathlib import Path
from collections import Counter
from math import prod

def need(x,msg):
    if not x:raise ValueError(msg)

def key(d):return tuple(d['shape']),d['q'],d['m']

def main(ledger,live,out):
    rows=json.loads(Path(ledger).read_text());w=json.loads(Path(live).read_text());src={key(r):r['normalized_covers'] for r in w['open8_results']}
    need(len(rows)==len({key(e) for e in rows})==22,'unique classification keys');total=Counter();zero=0;res=[]
    for e in rows:
        t,q,m=key(e);S=e['covers'];n=e['normalized_covers'];need(n==len(S)==len({tuple(tuple(v) for v in s) for s in S}),('unique',t,q,m))
        for A,B,C,D in S:
            sets=[A,B,C,D];need(tuple(map(len,sets))==t and all(len(set(s))==len(s) and sum(s)%q==0 for s in sets),('sizes/center',t,q,m))
            need(all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B),('cover',t,q,m))
            if all(sum(v*v for v in s)%q==0 for s in sets):zero+=1
        if e['status']=='HOLD_HIGHER_NULLITY':need(src[key(e)]==n,('W77 per-key discrepancy',t,q,m))
        total[e['status']]+=n
        res.append({k:v for k,v in e.items() if k!='covers'} | {'example':S[0] if S else None,'cover_list_sha256':hashlib.sha256(json.dumps(S,separators=(',',':')).encode()).hexdigest()})
    need(dict(total)=={'HOLD_HIGHER_NULLITY':437,'LOCAL_COVER':245,'KNOWN_LOCAL_COVER_HIGHER_NULLITY':546},('status totals',total))
    need(zero==0,('weight2-zero actual covers',zero))
    Path(out).write_text(json.dumps({'keys':res,'counts':total,'zero_weight2_covers':zero},indent=2)+'\n')
    print('PASS per-key counts 8/8; 245+437+546 =',sum(total.values()),'distinct normalized covers, zero weight2 covers',zero)
if __name__=='__main__':main(*sys.argv[1:])
