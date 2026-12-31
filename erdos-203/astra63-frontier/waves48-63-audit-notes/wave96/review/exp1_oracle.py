#!/usr/bin/env python3
"""Independent arithmetic oracle for W96 Exp1. Membership, not completeness."""
import math
import json
import importlib.util
import pathlib
import subprocess
import tempfile
import sys

if len(sys.argv) != 2:
    raise SystemExit('usage: exp1_oracle.py PATH_TO_EXP1_SOURCE')
SRC=pathlib.Path(sys.argv[1])
spec=importlib.util.spec_from_file_location("candidate",SRC)
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

def naive_prime(p):
    return p >= 2 and all(p % k != 0 for k in range(2,math.isqrt(p)+1))

def order(base,p):
    x=1
    for i in range(1,p):
        x=x*base%p
        if x==1:
            return i
    raise ArithmeticError("no order")

def check(condition,msg):
    if not condition:
        raise RuntimeError(msg)

primes=[p for p in range(5,1000) if naive_prime(p)]
orders={p:math.lcm(order(2,p),order(3,p)) for p in primes}
comps=0
for L in range(1,257):
    for p,e in orders.items():
        res=m.audit_payload({"bases":[2,3],"period":L,"claimed_primes":[p]})
        check((res["status"]=="PASS")== (L%e==0), f'period {L}, p {p}')
        comps+=1
prime_comps=0
for p in range(0,10000):
    check(m.is_prime_deterministic(p)==naive_prime(p),f'prime {p}')
    prime_comps+=1

# Independent Euclidean GCD, binary exponent via repeated multiplication.
A=B=1
for L in range(1,513):
    A*=2
    B*=3
    a,b=A-1,B-1
    while b:
        a,b=b,a%b
    check(m.exact_cyclotomic_gcd_small(L)==a,f'gcd {L}')
    check(m.audit_payload({"bases":[2,3],"period":L,"claimed_primes":[]})["gcd_bit_length"]==a.bit_length(),f'length {L}')

cli_examples={
 "full_L12": [{"bases":[2,3],"period":12,"claimed_primes":[5,7,13]},True],
 "partial_L12": [{"bases":[2,3],"period":12,"claimed_primes":[5]},True],
 "empty_L12": [{"bases":[2,3],"period":12,"claimed_primes":[]},True],
 "wrong_L12": [{"bases":[2,3],"period":12,"claimed_primes":[11]},False],
 "composite_L12": [{"bases":[2,3],"period":12,"claimed_primes":[455]},False],
 "duplicate_L12": [{"bases":[2,3],"period":12,"claimed_primes":[5,5]},False],
 "L2000": [{"bases":[2,3],"period":2000,"claimed_primes":[5]},True],
 "L2001": [{"bases":[2,3],"period":2001,"claimed_primes":[]},True],
 "L100000": [{"bases":[2,3],"period":100000,"claimed_primes":[5]},True],
 "L100001": [{"bases":[2,3],"period":100001,"claimed_primes":[]},False],
}
cli_results={}
with tempfile.TemporaryDirectory() as tmp:
    for key,(data,expected) in cli_examples.items():
        path=pathlib.Path(tmp)/"sample.json"
        path.write_text(json.dumps(data))
        p=subprocess.run([sys.executable,"-BO",str(SRC),"--audit-json",str(path)],capture_output=True,text=True)
        r=json.loads(p.stdout)
        check((p.returncode==0)==expected and (r["status"]=="PASS")==expected,key)
        cli_results[key]=r

print(json.dumps({"prime_membership_comparisons":comps,"prime_predicate_comparisons":prime_comps,"exact_gcd_and_bit_lengths":512,"cli":cli_results},indent=2))
