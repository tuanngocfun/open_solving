#!/usr/bin/env python3
"""Wave66 mathematical checker contract countermodels (synthetic, not real cover counterexamples)."""
from pathlib import Path
import subprocess, tempfile, json, sys, importlib.util

base=Path(__file__).resolve().parent.parent
# Works in original workspace or in repo, where source/ is the untouched snapshot.
source=base/"unpack"
if not source.exists():
    source=base.parent/"source"
if len(sys.argv)==3:
    source=Path(sys.argv[1])
    h3=Path(sys.argv[2])
else:
    h3=base.parent/"w65-input"/"derived-h3"/"certify_beta11_h3_all_minors.py"
finite=source/"02_issue3_replay_and_s18"/"replay_finite_certificate_w66.py"
spec=importlib.util.spec_from_file_location("replay",finite)
r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
def require(cond,msg):
    if not cond: raise RuntimeError(msg)
gmp,MpZ,libc=r.load_gmp()
require(r.naive_full_gcd_int(gmp,MpZ,libc,4)==5,"fixture gcd")
require(pow(2,4,5)==pow(3,4,5)==1 and all(pow(2,i,5)!=1 for i in (1,2,3)),"fixture order")
print("Fixture L=4: full gcd=5, joint order=4")
for g,b in ((1,1),(5,3)):
    row=f"4\t{b}\t0\t0\t0\t0\t0\t1\t0\t{g}"
    result=r.validate_stage_b_row(row.split("\t"),"synthetic")
    print("Original stage-B validator accepted:",result)
result=r.validate_d1_14col_row("4\t0\t0\t0\tFREE_GT_1\t0\t3\t5\t5\t1\t1/5\t1/5\t4/5\tCLOSED_GT1_FACTORED".split("\t"))
print("Original 14-column validator accepts bound 1/5 rather than 1/4:",result)
out=subprocess.run([sys.executable,"-B","-O",str(finite)],capture_output=True,text=True,check=True)
print("Original CLI no track:",out.stdout.strip())
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    f=p/"empty.json";f.write_text(json.dumps({"tested":[],"live":[]}))
    script=source/"01_issue4_live_and_primality"/"w66_issue4_live_audit_and_solver.py"
    out=subprocess.run([sys.executable,"-B","-O",str(script),"--h3-script",str(h3),"--cache-json",str(f),"--out-dir",str(p/"out")],capture_output=True,text=True,check=True)
    print("Original H3 empty cache:",out.stdout.strip())
print("All synthetic checker contract regressions reproduced. No real mathematical counterexample claimed.")
