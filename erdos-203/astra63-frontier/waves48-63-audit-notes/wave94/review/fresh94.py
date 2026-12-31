#!/usr/bin/env python3
"""Independent Wave 94 fresh-verifier oracle/probe; run with SOURCE_DIR, no changes to source."""
from pathlib import Path
from fractions import Fraction
import sys, math, hashlib, json, tempfile, subprocess, dataclasses

src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
import w94_fresh_verifier as v

def factor_trial(n):
    factors={}
    d=2
    while d*d<=n:
        while n%d==0:
            factors[d]=factors.get(d,0)+1
            n//=d
        d+=1
    if n>1:
        factors[n]=1
    return factors

def brute_joint_order(L,p):
    for e in range(1,L+1):
        if pow(2,e,p)==pow(3,e,p)==1:
            return e
    raise ValueError((L,p))

def witness(L, ps, mass):
    data=json.dumps({"period_L":L,"residual_tail_num":0,"known_prime_factors":ps,"known_mass_num":mass.numerator,"known_mass_den":mass.denominator}).encode()
    return v.verify_zero_tail_witness(L,data,hashlib.sha256(data).hexdigest(),allow_python_exact_for_selftest=True)

summary={"native_GMP":v.HAS_GMPY2,"dual_gcd":0,"zero_tail_complete":0,"zero_tail_empty_unit_rejected":0,"zero_tail_incomplete_rejected":0,"zero_tail_duplicate_rejected":0,"zero_tail_mass_mutation_rejected":0,"repeated_prime_power_cases":0,"residual_probes":{},"cli_probes":{}}
def must(condition,obj):
    if not condition:
        raise RuntimeError(obj)
for L in range(1,129):
    G=math.gcd((1<<L)-1,3**L-1)
    f=factor_trial(G)
    mass=sum((Fraction(1,brute_joint_order(L,p)) for p in f),Fraction(0))
    g=v.dual_route_joint_gcd_verify(L,G,allow_python_exact_for_selftest=True)
    must(g.ok and g.metrics["gcd"]==G,(L,g))
    must(not v.dual_route_joint_gcd_verify(L,G+1,allow_python_exact_for_selftest=True).ok,L)
    summary["dual_gcd"]+=1
    r=witness(L,list(f),mass)
    if f:
        must(r.ok==(mass<1),(L,mass,r))
        summary["zero_tail_complete"]+=1
        if any(k>1 for k in f.values()):
            summary["repeated_prime_power_cases"]+=1
        must(not witness(L,list(f)+[next(iter(f))],mass).ok,L)
        summary["zero_tail_duplicate_rejected"]+=1
        must(not witness(L,list(f),mass+Fraction(1,999983)).ok,L)
        summary["zero_tail_mass_mutation_rejected"]+=1
        if len(f)>1:
            must(not witness(L,list(f)[:-1],mass).ok,L)
            summary["zero_tail_incomplete_rejected"]+=1
    else:
        must(not r.ok,(L,r))
        summary["zero_tail_empty_unit_rejected"]+=1
# L=12: G=455=5*7*13. e_p(5,7,13)=(4,6,12). Known=1/4, R=91.
# Actual residual = 1/6 + 1/12 = 1/4. Wrong bins are accepted with exact R.
for label,args in {
    "correct":(12,91,[(6,1,7),(12,1,13)],1,4,1,4),
    "wrong_order_and_count":(12,91,[(12,1,91)],1,12,1,4),
    "wrong_order_only":(12,91,[(4,1,13),(12,1,7)],1,3,1,4),
    "known_mass_forged":(12,91,[(6,1,7),(12,1,13)],1,4,1,999999),
    "arbitrary_residual":(12,997,[(12,1,997)],1,12,1,999999),
    "wrong_prime_count":(12,455,[(12,1,455)],1,12,1,999999),
    "accepted_wrong_total_despite_real_mass":(12,91,[(12,1,91)],1,12,1,999999),
    "incomplete_bins_rejected":(12,91,[(6,1,7)],1,6,1,4),
    "empty_bins_rejected":(12,91,[],0,1,1,4),
}.items():
    r=v.verify_residual_fraction_bound(*args)
    summary["residual_probes"][label]=dataclasses.asdict(r)
    must(r.ok==("rejected" not in label),(label,r))
# CLI tests: intentionally distinguish GCD-only scope and malformed inputs.
header="L\tbase\tmodulus\tclaimed_gcd\n"
valid="12\t2\t455\t455\n12\t3\t455\t455\n"
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/"probe.tsv"
    for label,raw in {
        "valid_L12_only":header+valid,
        "off_cohort_unit_GCD_L1":header+"1\t2\t1\t1\n1\t3\t1\t1\n",
        "wrong_modulus":header+"12\t2\t42\t455\n12\t3\t455\t455\n",
        "reversed_bases":header+"12\t3\t455\t455\n12\t2\t455\t455\n",
        "out_of_order_periods":header+valid+"1\t2\t1\t1\n1\t3\t1\t1\n",
        "duplicate_period":header+valid+valid,
        "blank_internal":header+valid.replace("\n","\n\n",1),
        "wrong_GCD":header+valid.replace("455","5"),
        "noncanonical_int":header+valid.replace("455","0455"),
        "oversized_decimal":header+valid.replace("455","9"*4500),
    }.items():
        p.write_text(raw)
        cmd=[sys.executable,"-B",str(src/"w94_fresh_verifier.py"),"--verify",str(p)]
        proc=subprocess.run(cmd,capture_output=True,text=True)
        try:
            report=json.loads(proc.stdout)
        except ValueError:
            report={"stderr_tail":proc.stderr.splitlines()[-1:]}
        summary["cli_probes"][label]={"exit":proc.returncode,"report":report}
    proc=subprocess.run([sys.executable,"-B",str(src/"w94_fresh_verifier.py"),"--verify",str(p),"--audit-ast",str(src/"w94_fresh_verifier.py")],capture_output=True,text=True)
    summary["cli_probes"]["mixed_mode"]={"exit":proc.returncode}
print(json.dumps(summary,indent=2,sort_keys=True))
