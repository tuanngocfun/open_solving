#!/usr/bin/env python3
"""Recompute all labelled factor-input integers using pinned W65 arithmetic.
Factorization is witness-driven; this intentionally does not re-prove W65's
necessary-support lemmas or classify the finite-field covers.
Run: python -B -O replay_factor_inputs.py GENERATOR JSONL
"""
import hashlib, json, math, sys, types
from pathlib import Path
PIN = '69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd'
def require(cond,msg):
    if not cond: raise RuntimeError(msg)
def edit(s, old, new):
    require(s.count(old)==1, f'generator marker mismatch: {old}')
    return s.replace(old,new)
def main():
    src=Path(sys.argv[1]); rows=[json.loads(x) for x in Path(sys.argv[2]).read_text().splitlines()]
    require(len(rows)==48,'must supply 48 rows')
    raw=src.read_bytes(); require(hashlib.sha256(raw).hexdigest()==PIN,'pin mismatch'); s=raw.decode()
    s=edit(s,'ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=True)','ps, cof = witness(label, n)')
    s=edit(s,'    cof4 = r4\n','    cof4 = r4\n    r4_ps=set()\n')
    s=edit(s,'            all_bad_primes.add(p)\n','            all_bad_primes.add(p)\n            r4_ps.add(p)\n')
    s=edit(s,'        all_bad_primes.add(cof4)\n        cof4 = 1','        all_bad_primes.add(cof4)\n        r4_ps.add(cof4)\n        cof4 = 1')
    s=edit(s,'    used_w5 = False','    w4_ps, w4_cof=witness("R4_small_or_prime",r4)\n    require(r4_ps==w4_ps and cof4==w4_cof,"R4 witness mismatch")\n    used_w5 = False')
    s=edit(s,'    tested = []\n    live = []\n    for q in sorted(all_bad_primes):','    return all_bad_primes\n    tested = []\n    live = []\n    for q in sorted(all_bad_primes):')
    mod=types.ModuleType('w65_exact_labels'); mod.__file__=str(src); exec(compile(s,str(src),'exec'),mod.__dict__)
    cases=mod.enumerate_h3_outside_k0(); total=0
    require(len(cases)==48,'source row count')
    for i, (case, rec) in enumerate(zip(cases,rows),1):
        tup, fp, exp=case; require(rec['row']==i and list(tup)==rec['tup'],f'row {i} tuple/index mismatch')
        witness_iter=iter(rec['factor_inputs'])
        def witness(label,n):
            nonlocal total
            item=next(witness_iter,None); require(item is not None,f'row {i} missing {label}')
            lbl,orig,vals,cof=item
            require(label==lbl and abs(int(n))==int(orig),f'row {i} factor input mismatch {label}')
            require(type(cof) is int and cof>=1,f'row {i} invalid cofactor')
            require(orig==0 or math.prod(int(q)**e for q,e in vals.items())*cof==orig,f'row {i} product')
            require(all(str(int(q))==q and int(q)>=2 and type(e) is int and e>=1 and cof%int(q)!=0 for q,e in vals.items()),f'row {i} invalid exponent')
            total+=1
            return set(map(int,vals)),cof
        mod.witness=witness
        actual=mod.analyze_h3_factor_z(*tup,fp)
        require(next(witness_iter,None) is None,f'row {i} extra factor input')
        require(actual==set(map(int,rec['roots'])),f'row {i} support differs')
        print(f'row {i}: {len(actual)} moduli, factor-input witnesses EXACT',flush=True)
    require(total==366,f'expected 366 actual {total}')
    print(f'PASS 48/48 source rows; {total}/366 exact factor-input integers; all support sets match. Pair with independent primality and root checks.')
if __name__=='__main__': main()
