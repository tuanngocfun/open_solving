#!/usr/bin/env python3
"""Strict ledger shape check. Not a mathematical verifier by itself.
Run before the exact W65 factor-input replay and independent W73 polynomial-root verifier.
"""
import json,sys
from pathlib import Path

def require(cond,msg):
    if not cond: raise ValueError(msg)

def unique(pairs):
    result={}
    for k,v in pairs:
        require(k not in result,f'duplicate JSON key: {k}')
        result[k]=v
    return result

def parse(path):
    rows=[json.loads(l,object_pairs_hook=unique) for l in Path(path).read_text().splitlines()]
    require(len(rows)==48,'expected 48 rows')
    factors=inc=rb=zero=roots=0; moduli=set()
    for i,r in enumerate(rows,1):
        require(type(r['row']) is int and r['row']==i,'row IDs must be exact ordered integers')
        require(len(r['tup'])==4 and all(type(a) is int for a in r['tup']),'tuple shape')
        require(type(r['factor_inputs']) is list and len(r['factor_inputs'])>=6,'factor input count')
        labs=set()
        for lab,n,ps,c in r['factor_inputs']:
            require(type(lab) is str and lab not in labs,'duplicate or malformed factor label')
            labs.add(lab); factors+=1
            require(type(n) is int and n>0 and type(c) is int and c>=1,'invalid product witness')
            require(all(str(int(q))==q and int(q)>=2 and type(e) is int and e>=1 for q,e in ps.items()),'invalid factor key or exponent')
        require({'fp_LC','M1','v2','u3','M4','R4_small_or_prime'}<=labs,'missing required factor input')
        for q,ms in r['roots'].items():
            require(str(int(q))==q and int(q)>=2,'noncanonical modulus')
            require(type(ms) is list and all(type(m) is int and 2<=m<int(q)-1 for m in ms),'malformed root list')
            require(len(ms)==len(set(ms)),'duplicate root')
            inc+=1; roots+=len(ms); moduli.add(int(q))
            if ms: rb+=1
            else: zero+=1
        require(r['probable_only']==sorted(int(q) for q in r['roots'] if int(q)>=2**64),'>=64 target list mismatch')
    require((factors,inc,rb,zero,roots,len(moduli))==(366,523,269,254,511,170),'aggregate scope mismatch')
    print('PASS scope: exact 48 rows, 366 inputs, 523 incidences, 511 roots, 170 moduli; mathematics checked separately')
if __name__=='__main__': parse(sys.argv[1])
