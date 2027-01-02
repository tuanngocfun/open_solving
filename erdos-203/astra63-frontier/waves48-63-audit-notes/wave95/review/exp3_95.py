#!/usr/bin/env python3
"""Independent finite unit-group and event oracle for W95 Exp3."""
from fractions import Fraction
from pathlib import Path
from collections import Counter
import importlib.util
import json
import math
import subprocess
import sys

src=Path(sys.argv[1]).resolve()/"w95_exp3_bbmst_2d_prototype.py"
spec=importlib.util.spec_from_file_location("incoming_exp3", src)
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
primes=[n for n in range(5,68) if all(n%d for d in range(2,math.isqrt(n)+1))]
def independent_order(b,p):
    if b%p==0: return 0
    return min(i for i in range(1,p) if pow(b,i,p)==1)
def check(a,b,desc):
    if a!=b: raise RuntimeError((desc,a,b))
counts=Counter()
for p in primes:
    for b in range(-p,p+1):
        check(mod.mult_order(b,p),independent_order(b,p),("order",p,b));counts["orders"]+=1
    H={pow(2,a,p)*pow(3,b,p)%p for a in range(p-1) for b in range(p-1)}
    diag={pow(6,t,p) for t in range(p-1)}
    check(len(H),math.lcm(independent_order(2,p),independent_order(3,p)),p)
    for m in range(p):
        z=(-pow(m,-1,p))%p if m else 0
        want=Fraction(1,len(H)) if z in H else Fraction(0)
        wantd=Fraction(1,len(diag)) if z in diag else Fraction(0)
        check(mod.exact_2d_hit_density(p,m),want,("2d",p,m))
        check(mod.exact_diagonal_hit_density(p,m),wantd,("diag",p,m))
        counts["2d"]+=1;counts["diagonal"]+=1
print("EXACT ORACLES",dict(counts))
for p,m in [(23,22),(5,4),(23,1)]:
    print("WITNESS",p,m,"2D",mod.exact_2d_hit_density(p,m),"diagonal",mod.exact_diagonal_hit_density(p,m))
bad=["[]",'{"primes":[5],"primes":[7]}','{"primes":[NaN]}','{"primes":[Infinity]}','{"primes":[1e99999]}','{"primes":[2.0]}','{"primes":[5],"extra":true}','{"primes":[]}','{}','{"primes":5}']
for raw in bad:
    try: mod.strict_json_loads(raw)
    except ValueError: continue
    raise RuntimeError(("not rejected",raw))
print("JSON structural rejects",len(bad))
for x in [[True],[4],[-3],[0],[5,5],[None],[{}],[[5]],["5"]]:
    raw=json.dumps({"primes":x}); print("JSON semantic parser accepts",raw,mod.strict_json_loads(raw))
for p in [1,2,3,4,9,-5,True]:
    try: print("API domain",repr(p),mod.exact_2d_hit_density(p),mod.exact_diagonal_hit_density(p))
    except Exception as e: print("API domain",repr(p),type(e).__name__,str(e))
sub=subprocess.run([sys.executable,"-BO",str(src),"--selftest"],capture_output=True,text=True)
out=json.loads(sub.stdout)
check(sub.returncode,0,"selftest exit")
check(out.get("proof_certified"),False,"proof scope")
check(out.get("domain_certified"),False,"domain scope")
check(out.get("all_passed"),True,"selftest")
print("SELFTEST",json.dumps(out,sort_keys=True))
sub=subprocess.run([sys.executable,"-B",str(src),"--input","dummy.json"],capture_output=True,text=True)
print("CLI only selftest, input flag rejected",sub.returncode)
print("PASS scoped finite research arithmetic; no conditional-domain certificate")
