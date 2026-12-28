#!/usr/bin/env python3
"""Negative controls for input pin and schema, comparison to original W68 gate.
The original APR-CL subprocess is replaced *only in this regression* by the
set of large primes separately established by exact certificates. No claim
of a real APR-CL run is made.
"""
import tempfile
import json
import sys
from pathlib import Path
import contextlib
import io
from verify_pinned_cache_primality import checked_pin, PINS, inspect_cache, load_module, require

def main():
    cache, original, ecpp = map(Path,sys.argv[1:])
    checked_pin(cache,PINS["cache"])
    data=json.loads(cache.read_text())
    Q,_=inspect_cache(data)
    large={q for q in Q if q>=2**64}
    module=load_module(original,"original")
    # independently proved large set, using stub solely to isolate input gating
    def certified_stub(items):
        return {x:int(x in large) for x in items}
    module.gp_aprcl_isprime=certified_stub
    with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as workdir:
        tests=[]
        a=dict(data)
        a["tested"]=[x for x in data["tested"] if x[0]!=1]
        a["live"]=[x for x in data["live"] if x[0]!=1]
        tests.append(("delete_row",a))
        a=dict(data)
        a["live"]=[]
        tests.append(("empty_live",a))
        a=dict(data)
        a["tested"]=data["tested"]+[data["tested"][0]]
        tests.append(("duplicate_pair",a))
        a=dict(data)
        a["tested"]=[x for x in data["tested"] if x[2]!=13]
        a["live"]=[x for x in data["live"] if x[2]!=13]
        tests.append(("delete_modulus",a))
        original_success=0
        strict_reject=0
        for name,mut in tests:
            p=Path(workdir)/f"{name}.json"
            p.write_text(json.dumps(mut))
            saved=sys.argv
            capture=io.StringIO()
            try:
                sys.argv=[str(original),str(p),str(ecpp)]
                with contextlib.redirect_stdout(capture):
                    module.main()
            except Exception as ex:
                print("Original unexpectedly rejected",name,str(ex))
            else:
                original_success+=1
                print("Original accepts",name,[l for l in capture.getvalue().splitlines() if l.startswith("DISTINCT") or l.startswith("PRIMALITY")])
            finally:
                sys.argv=saved
            try:
                checked_pin(p,PINS["cache"])
            except ValueError:
                strict_reject+=1
            else:
                raise RuntimeError(f"pin accepted mutation {name}")
            try:
                inspect_cache(mut)
            except ValueError:
                print("Pinned wrapper rejects",name,"by both digest and schema")
            else:
                raise RuntimeError(f"schema accepted mutation {name}")
    require(original_success==4 and strict_reject==4,"unexpected regression count")
    print("4/4 original accepts (dependency stub for already certified primes); 4/4 strict pin/schema rejects.")

if __name__=="__main__":
    main()
