"""Recheck independent GMP oracle against W97 arithmetic and W96 digests.

Usage: python -BO m1_oracle.py SOURCE_DIR CXX_ORACLE_TSV
"""
import copy
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

def require(condition,message):
    if not condition:
        raise RuntimeError(message)

sys.path.insert(0,sys.argv[1])
import w97_m1_arithmetic_freeze as w97
from collections import defaultdict
g={}
records=defaultdict(list)
for line in Path(sys.argv[2]).read_text().splitlines():
    fields=line.split()
    L=int(fields[1])
    if fields[0]=="G":
        require(L not in g,"duplicate G")
        g[L]=int(fields[2])
    elif fields[0]=="P":
        p,v,o2,o3,j=map(int,fields[2:])
        records[L].append(dict(p=p,valuation=v,ord2=o2,ord3=o3,joint_order=j))
    else: raise RuntimeError("bad row")
previous={55440:"609ed2b61fcc4a6298cc12381645b13a5c20861666e1960aa0bce2d9606ee1bb",
          65520:"09e4d23ec20a1724bfee7b98659b83fc062eda589ddde4d2a54664df9c27140e"}
out={}
for L in (12,55440,65520):
    recs=records[L]
    require(len(recs)==len({r["p"] for r in recs}),"duplicate record")
    require(math.prod(r["p"]**r["valuation"] for r in recs)==g[L],"factor product")
    require(g[L]==math.gcd((1<<L)-1,3**L-1),"full independent Python GCD")
    require(g[L]==math.gcd((1<<L)-1,(pow(3,L,(1<<L)-1)-1)%((1<<L)-1)),"modular GCD")
    for r in recs:
        p=r["p"]
        require(all(p%d for d in range(2,math.isqrt(p)+1)),"composite")
        require(pow(2,r["ord2"],p)==1 and pow(3,r["ord3"],p)==1,"bad order")
        require(all(pow(2,k,p)!=1 for k in range(1,r["ord2"])),"ord2 not exact")
        require(all(pow(3,k,p)!=1 for k in range(1,r["ord3"])),"ord3 not exact")
    sh=hashlib.sha256(json.dumps(recs,separators=(",",":"),sort_keys=True).encode()).hexdigest()
    frac=lambda denom: sum((Fraction(1,denom(r)) for r in recs),Fraction(0))
    pm1,joint=frac(lambda r:r["p"]-1),frac(lambda r:r["joint_order"])
    expected=dict(period=L, gcd_bit_length=g[L].bit_length(),g_sha256=hashlib.sha256(str(g[L]).encode("ascii")).hexdigest(),
             dual_route_equal=True,prime_count=len(recs),primes=[r["p"] for r in recs],prime_records=recs,
             sum_inv_pm1=f"{pm1.numerator}/{pm1.denominator}",sum_inv_lcm=f"{joint.numerator}/{joint.denominator}",
             table_sha256=sh,density_sum_status="receipt_only")
    actual=w97.build_frozen_arithmetic(L)
    require(actual==expected,f"W97 output mismatch {L}")
    require(w97.verify_frozen_receipt(actual)==(True,"",[]),f"valid receipt rejected {L}")
    if L in previous: require(sh==previous[L],"W96 digest mismatch")
    # Ordinary semantic consistency check of declared redundant metadata.
    rejected={}
    for key,bad in [("gcd_bit_length",0),("primes",[]),("table_sha256","0"*64),
                    ("g_sha256","0"*64),("prime_count",0),("dual_route_equal",False),
                    ("density_sum_status","not_receipt_only"),("sum_inv_lcm","0/1")]:
        changed=copy.deepcopy(actual); changed[key]=bad
        ok,code,_=w97.verify_frozen_receipt(changed)
        rejected[key]={"rejected":not ok,"code":code}
    require(all(rejected[k]["rejected"] for k in ["gcd_bit_length","primes","table_sha256","sum_inv_lcm"]),"claimed W96 repairs not upheld")
    out[str(L)]={k:v for k,v in expected.items() if k not in ["prime_records","primes"]} | {
        "g_digits":len(str(g[L])),"max_prime":max(r["p"] for r in recs),"max_valuation":max(r["valuation"] for r in recs),
        "w96_digest_match":L not in previous or sh==previous[L],"actual_equal_to_cpp_oracle":True,
        "declared_metadata_consistency":rejected}
# Pinned parameter is a contract name; verify actual scope for a valid unpinned period.
rec=w97.build_frozen_arithmetic(6)
out["unpinned_period6"]={"require_pinned_true_receipt_accepted":w97.verify_frozen_receipt(rec,require_pinned=True)[0],
                         "gcd":g.get(6,7),"scope":"valid mathematical arithmetic, not pinned M1 universe"}
print(json.dumps(out,indent=2,sort_keys=True))
