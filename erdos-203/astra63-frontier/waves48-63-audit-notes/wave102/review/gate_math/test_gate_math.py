#!/usr/bin/env python3
"""Tiny exact mathematical gate regressions. No external inputs needed except W102 stock."""
import json, math, subprocess, tempfile, pathlib, sys, copy
pkg = pathlib.Path(sys.argv[1])
gcd_bin = sys.argv[2]
fan_bin = sys.argv[3]

L=12
primes=[5,7,13]
G=math.gcd(2**L-1,3**L-1)
if G != math.prod(primes):
    raise SystemExit("fixture factorization failed")

def doc(n,B,width=2,**fields):
    row=dict(L=L,n=n,width=width,gcd_bit_length=G.bit_length(),
             B_direct=B,margin=n-B,strict_ok=True,
             factors=[dict(p=p,v=1) for p in primes],**fields)
    return {"summary":{"row_count":1,"unique_prime_count":3,
        "total_valuation_count":3,"min_prime":5,"max_prime":13,
        "width_2_count":int(width==2),"width_3_count":int(width==3),
        "min_margin":n-B,"max_margin":n-B},"certificates":[row],
        "pocklington_proofs":{}}

# For a one-point witness set, selecting any prime's matching fibre covers it.
point=(0,0)
if any(pow(2,point[0],p)*pow(3,point[1],p)%p!=1 for p in primes):
    raise SystemExit("single-point fixture invalid")
tests=[
    ("honest_cpp",doc(20,11,centers=[5,7],min_cost_dp=0,B_from_dp=11),["--fan-bin",fan_bin],True),
    ("one_point_cpp",doc(1,0),["--fan-bin",fan_bin],False),
    ("one_point_claimed_terms",doc(1,0,fan_terms=[]),["--pure-python"],False),
    ("one_point_claimed_assignments",doc(1,0,center_assignments=[[]],outside_upper_bound=0),["--pure-python"],False),
    ("cpp_unbound_metadata",doc(20,11,3,centers=[5,7,13],prime_count=999,min_cost_dp=-17,B_from_dp=0),["--fan-bin",fan_bin],False),
    ("cpp_unbound_margin",doc(20,11,centers=[5,7]),["--fan-bin",fan_bin],False),
]
tests[-1][1]["certificates"][0]["margin"]=123
results=[]
with tempfile.TemporaryDirectory() as td:
    for name,fixture,flags,expected in tests:
        p=pathlib.Path(td)/(name+".json")
        p.write_text(json.dumps(fixture))
        cmd=[sys.executable,"-BO",str(pkg/"w102_hardened_verifier_v2.py"),"--gcd-bin",gcd_bin,*flags,str(p)]
        r=subprocess.run(cmd,capture_output=True,text=True,check=False)
        a=json.loads(r.stdout)
        results.append(dict(name=name,expected_pass=expected,actual_pass=r.returncode==0,returncode=r.returncode,output=a))
print(json.dumps({"oracle":{"G":G,"one_point_actual_cover":True},"results":results},indent=2))
