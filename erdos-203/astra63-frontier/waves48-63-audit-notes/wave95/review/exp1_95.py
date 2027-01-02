#!/usr/bin/env python3
"""Independent W95 Exp1 probes. Usage: python -B exp1_95.py SOURCE_DIR."""
import itertools, math, subprocess, sys, pathlib, importlib.util, json
src=pathlib.Path(sys.argv[1]).resolve()/"w95_exp1_bernstein_cyclotomic_gcd.py"
spec=importlib.util.spec_from_file_location("target",src); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
def check(v,msg):
 if not v: raise RuntimeError(msg)
primes=[n for n in range(2,500) if all(n%d for d in range(2,math.isqrt(n)+1))]
def brute_order(a,p):
 r=1
 for k in range(1,p):
  r=(r*a)%p
  if r==1:return k
 return 0
comparisons=0
for L in range(1,129):
 for bases in ([2,3],[2,3,5],[3,7],[2,2]):
  expected=[p for p in primes if all((o:=brute_order(a,p)) and L%o==0 for a in bases)]
  got=m.audit_cyclotomic_candidates(L,bases,primes)
  check(got["passed"] and got["hits"]==expected,(L,bases,got,expected))
  check(got["joint_gcd_bits"]==math.gcd(*(b**L-1 for b in bases)).bit_length(),"gcd")
  comparisons+=len(primes)
print("oracle prime-membership comparisons",comparisons,"period/base lists",128*4)
for case,L,b,c in [
 ("composite",12,[2,3],[455]),
 ("duplicate",12,[2,3],[5,5]),
 ("bool_period",True,[2,3],[5]),
 ("bool_candidate",12,[2,3],[True]),
 ("oversize_base",12,[2,2**32+1],[5]),
 ("empty_bases",12,[],[5]),
 ("empty_candidates",12,[2,3],[])]:
 r=m.audit_cyclotomic_candidates(L,b,c);check(not r["passed"],case);print(case,r)
for s in ['{"x":1}', '{"period_L":1,"period_L":2}','{"period_L":1e99999}', '{"period_L":NaN}', '[]']:
 try:m.strict_json_loads(s)
 except ValueError as e:print("JSON_REJECT",str(e))
 else:raise RuntimeError(s)
for tag,L,b,c in [("omitted_true_primes",12,[2,3],[5]),("no_period_cap_129",129,[2,3],[5]),("duplicate_bases",12,[2,2],[5,7,13])]:
 r=m.audit_cyclotomic_candidates(L,b,c);check(r["passed"],tag);print(tag,r)
# A 61-bit known prime takes far too long by trial division; the API has no candidate-prime magnitude cap.
try:
 p=subprocess.run([sys.executable,"-B","-c",f"import sys;sys.path.insert(0,{str(src.parent)!r});import w95_exp1_bernstein_cyclotomic_gcd as m;print(m.audit_cyclotomic_candidates(12,[2,3],[2305843009213693951]))"],capture_output=True,text=True,timeout=2)
 print("61-bit test returned",p.returncode,p.stdout.strip())
except subprocess.TimeoutExpired:print("61-bit prime timeout at 2s (no explicit HOLD limit)")
for flags in [["--selftest"],["--input","missing.json"],["--selftest","--input","missing.json"]]:
 p=subprocess.run([sys.executable,"-B",str(src),*flags],capture_output=True,text=True)
 print("CLI",flags,"rc",p.returncode,"out",p.stdout.strip().replace("\n"," ")[:400])
print("SCOPED AUDIT COMPLETE")
