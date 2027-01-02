"""Recompute pinned producer's factor inputs from algebra; validate supplied factorization witnesses, avoiding refactoring. Requires already checked prime certs."""
import hashlib, json, pathlib, types, sys
from collections import Counter
def require(b,msg):
    if not b: raise ValueError(msg)
base=pathlib.Path(sys.argv[1])
ledger=pathlib.Path(sys.argv[2])
src=base/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
raw=src.read_bytes()
require(hashlib.sha256(raw).hexdigest()=='69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd','pin')
s=raw.decode()
def one(old,new):
    global s
    require(s.count(old)==1,old)
    s=s.replace(old,new)
one('        ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=True)','        ps, cof = witness(label,n)')
one('    used_w5 = False','    record_r4(r4, cof4)\n    used_w5 = False')
one('    for q in sorted(all_bad_primes):','    require(all_bad_primes == expected_union(), "support mismatch")\n    for q in []:')
mod=types.ModuleType('pinned_w65'); mod.__file__=str(src)
exec(compile(s,str(src),'exec'),mod.__dict__)
rows=[json.loads(x) for x in ledger.read_text().splitlines()]
h=mod.enumerate_h3_outside_k0()
require(len(rows)==len(h)==48,'row count')
def check_record(record,label,n):
    require(len(record)==4 and record[0]==label and type(record[1]) is int and record[1]==abs(int(n)),f'row={idx+1} label={label} actual-input={n} expected={record[:2]}')
    fac={int(k): v for k,v in record[2].items()}
    rem=record[3]
    prod=rem
    for q,e in fac.items():
        require(type(e) is int and q>=2 and e>=1 and rem%q!=0,'incorrect valuation')
        prod*=q**e
    require(prod==record[1] or (record[1]==0 and not fac),'product')
    return set(fac),rem
def get_record(label,n):
    rec=next(it)
    return check_record(rec,label,n)
def witness(label,n):
    a,b=get_record(label,n)
    require(b==1 or n==0,f'nontrivial residual {label}')
    return a,b
def record_r4(n,cof):
    a,b=get_record('R4_small_or_prime',n)
    require(b==cof,'R4 cofactor mismatch')
    require(all(n%p==0 for p in a),'R4 nondivisor')
def expected_union(): return set(map(int, row['roots']))
mod.witness=witness; mod.record_r4=record_r4; mod.expected_union=expected_union
for idx,(tup,fp,_) in enumerate(h):
    row=rows[idx]
    require(row['row']==idx+1 and row['tup']==list(tup),'tuple')
    it=iter(row['factor_inputs'])
    summary=mod.analyze_h3_factor_z(*tup,fp)
    require(next(it,None) is None,'surplus input')
    require(not summary['unfactored'],'unfactored')
    print(f'{idx+1}: {len(row["factor_inputs"])} exact inputs and {len(row["roots"])} support primes PASS',flush=True)
print('ALL 48 reconstructed factor-input rows PASS (pinned formula, not independent proof of formula validity)',flush=True)
