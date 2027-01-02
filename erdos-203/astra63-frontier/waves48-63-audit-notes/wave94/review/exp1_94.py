#!/usr/bin/env python3
"""Independent Exp1 audit. Usage: python -B exp1_94.py /path/to/w94/source"""
import hashlib
import json
import math
import pathlib
import subprocess
import sys
import tempfile

sys.path.insert(0, sys.argv[1])
import w94_exp1_bernstein_cyclotomic_gcd as target

def oracle_factors(n):
    # Distinct factors from a separate factorizer, different search strategy.
    from sympy import factorint
    return sorted(int(p) for p in factorint(n) if p >= 5)

def oracle_order(b, p):
    v = b % p
    for i in range(1,p):
        if v == 1:
            return i
        v = v*b % p
    raise ValueError("nonunit")

def cli(path, *args):
    result = subprocess.run([sys.executable, "-B", str(path), *args], capture_output=True, text=True, timeout=10)
    return {"rc":result.returncode,"stdout":result.stdout,"stderr":result.stderr}

def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)

primes = [x for x in range(5, 500) if all(x%d for d in range(2, math.isqrt(x)+1))]
orders = {p: math.lcm(oracle_order(2,p), oracle_order(3,p)) for p in primes}
n=0
for L in range(1,129):
    exact = oracle_factors(math.gcd((1<<L)-1,pow(3,L)-1))
    result=target.run_input_payload({"period_l":L,"candidate_primes":primes})
    want=[p for p,e in orders.items() if L%e==0]
    require(result["matched_primes"]==want, f"filter L={L}")
    require(result["omission_audit"]["exact_gcd_primes"]==exact,f"factor L={L}")
    require(result["omission_audit"]["omitted_primes"]==sorted(set(exact)-set(want)), f"omissions L={L}")
    n+=len(primes)
print("ORACLE_PASS", 128, n)
print("CAP129",target.run_input_payload({"period_l":129,"candidate_primes":primes}))
print("COMPOSITE",target.run_input_payload({"period_l":12,"candidate_primes":[5,7,13,35,65,91,455]}))
print("EMPTY_BASES_HELPER",target.filter_primes_joint_order_divides_l(1,[35],bases=[]))
print("OMISSION",target.run_input_payload({"period_l":12,"candidate_primes":[5]}))
print("INVALID_CASES",json.dumps([target.run_input_payload(x)["status"] for x in [{},{"period_l":True,"candidate_primes":[5]},{"period_l":0,"candidate_primes":[5]},{"period_l":12,"candidate_primes":[True]},{"period_l":12,"candidate_primes":[5],"bases":[]},{"period_l":12,"candidate_primes":[5],"bases":[1]}]]))
p=pathlib.Path(sys.argv[1])/"w94_exp1_bernstein_cyclotomic_gcd.py"
with tempfile.TemporaryDirectory() as t:
    j=pathlib.Path(t)/"input"
    j.write_text('{"period_l":12,"candidate_primes":[455]}')
    print("CLI_COMPOSITE_SHA",json.dumps(cli(p,"--input",str(j),"--expected-sha256",hashlib.sha256(j.read_bytes()).hexdigest())))
    print("CLI_BAD_SHA",json.dumps(cli(p,"--input",str(j),"--expected-sha256","0"*64)))
    print("CLI_MIXED",cli(p,"--input",str(j),"--selftest")["rc"])
    j.write_text('{"period_l":12,"period_l":9,"candidate_primes":[5]}')
    print("CLI_DUPKEY",json.dumps(cli(p,"--input",str(j))))
    j.write_text('{"period_l":12,"candidate_primes":[5],"ignored":1e999999}')
    print("CLI_NONFINITE_EXP",json.dumps(cli(p,"--input",str(j))))
with tempfile.TemporaryDirectory() as t:
    j=pathlib.Path(t)/"input"
    j.write_text(json.dumps({"period_l":1,"candidate_primes":[],"bases":[1<<127]}))
    try:
        out = subprocess.run([sys.executable,"-B",str(p),"--input",str(j)],capture_output=True,text=True,timeout=2)
        print("ARBITRARY_BASE_RUNTIME",out.returncode,out.stdout)
    except subprocess.TimeoutExpired:
        print("ARBITRARY_BASE_TIMEOUT_2S", "L=1, gcd=2^127-1")
