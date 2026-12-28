#!/usr/bin/env python3
"""Recover per-row factor support from the existing pinned W65 generator.
Instruments only support accounting; does not claim independent algebra derivation.
Primality is inherited SymPy (probable for >=2^64), not a universal certificate.
"""
import argparse,csv,hashlib,json,math,sys,types
from pathlib import Path
PIN="69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd"

def one_edit(s,old,new):
    if s.count(old)!=1:raise ValueError("expected unique source marker")
    return s.replace(old,new)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("summary",type=Path)
    p.add_argument("--first",type=int,default=1)
    p.add_argument("--last",type=int,default=8)
    a=p.parse_args()
    if not 1<=a.first<=a.last<=48:raise ValueError("row range")
    raw=a.source.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PIN:raise ValueError("source SHA mismatch")
    s=raw.decode()
    s=one_edit(s,"    all_bad_primes = set()","    all_bad_primes = set()\n    factor_inputs = []\n    def record(label,n,ps,cof):\n        original=abs(int(n)); v=original; vals={}\n        if not v: factor_inputs.append([label,0,{},int(cof)]); return\n        for q in sorted(ps):\n            count=0\n            while v%q==0: v//=q; count+=1\n            if not count: raise ValueError('nondividing reported factor')\n            vals[str(q)]=count\n        if v!=cof: raise ValueError('factor product mismatch')\n        factor_inputs.append([label,original,vals,int(cof)])")
    s=one_edit(s,"        all_bad_primes.update(ps)","        record(label,n,ps,cof)\n        all_bad_primes.update(ps)")
    s=one_edit(s,"    cof4 = r4\n","    cof4 = r4\n    r4_primes=set()\n")
    s=one_edit(s,"            all_bad_primes.add(p)","            all_bad_primes.add(p)\n            r4_primes.add(p)")
    s=one_edit(s,"        all_bad_primes.add(cof4)\n        cof4 = 1","        all_bad_primes.add(cof4)\n        r4_primes.add(cof4)\n        cof4 = 1")
    s=one_edit(s,"    used_w5 = False","    record('R4_small_or_prime',r4,r4_primes,cof4)\n    used_w5 = False")
    s=one_edit(s,'        "bad_prime_count": len(all_bad_primes),','        "bad_prime_count": len(all_bad_primes),\n        "bad_primes": sorted(all_bad_primes),\n        "factor_inputs": factor_inputs,')
    mod=types.ModuleType("w65_instrumented");mod.__file__=str(a.source)
    exec(compile(s,str(a.source),"exec"),mod.__dict__)
    mod.GMP_ECM_BIN="/nonexistent"
    h=mod.enumerate_h3_outside_k0()
    summary=list(csv.DictReader(a.summary.open(),delimiter="\t"))
    for i in range(a.first,a.last+1):
        tup,fp,exp=h[i-1]
        r=mod.analyze_h3_factor_z(*tup,fp)
        roots={}
        for q in r["bad_primes"]: roots[str(q)]=mod.roots_mod_p(fp,q)
        tested=sum(map(len,roots.values()))
        expected=summary[i-1]
        if r["unfactored"] or any(int(expected[key])!=v for key,v in [("bad_prime_count",len(roots)),("max_bad_prime",max(r["bad_primes"])),("roots_tested",tested)]):raise ValueError(f"row mismatch {i}")
        print(json.dumps(dict(row=i,tup=tup,roots=roots,factor_inputs=r["factor_inputs"],probable_only=[q for q in r["bad_primes"] if q>=2**64])),flush=True)
if __name__=="__main__": main()
