"""Check the mathematical empty-prime-pool contract; patch only in temporary copy."""
import math,sys,json,tempfile,shutil,subprocess,importlib
from pathlib import Path
incoming=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(incoming))
import w98_m1_arithmetic_freeze as m1
old=[]
periods=[]
for l in range(1,121):
 g=math.gcd(2**l-1,3**l-1)
 if g==1:
  periods.append(l)
  try: m1.build_frozen_arithmetic(l)
  except ValueError as e: old.append([l,str(e)])
with tempfile.TemporaryDirectory(prefix='empty_peer_') as tmp:
 p=Path(tmp)
 for f in incoming.glob('*.py'): shutil.copyfile(f,p/f.name)
 f=p/'w98_m1_arithmetic_freeze.py'
 f.write_text(f.read_text().replace('if pow(2, period, g1) != 1 or pow(3, period, g1) != 1:', 'if pow(2, period, g1) != 1 % g1 or pow(3, period, g1) != 1 % g1:'))
 shutil.copyfile(incoming/'w98_rup_lrat_checker.cpp',p/'w98_rup_lrat_checker.cpp')
 subprocess.run(['g++','-O2','-std=c++17','-Wall','-Wextra',str(p/'w98_rup_lrat_checker.cpp'),'-o',str(p/'check')],check=True,capture_output=True)
 script="""import json,sys
import w98_m1_arithmetic_freeze as m
import w98_compact_amo_binder as b
periods=json.loads(sys.argv[1]); out={'arith':0,'nonempty_unsat':0,'empty_sat_fail':0,'empty_sat_pass':0}
for l in periods:
 r=m.build_frozen_arithmetic(l)
 if r['prime_records'] or r['prime_count'] or r['sum_inv_lcm']!='0': raise ValueError(r)
 out['arith']+=1
 for enc in b.ENCODINGS:
  for points in [[(0,0)],[(0,0),(l-1,l-1)]]:
   bundle=b.build_signed_bundle(l,points,enc)
   v=b.verify_bound_bundle(bundle,'./check')
   if bundle['result']!='UNSAT' or v['status']!='PASS' or bundle['num_vars']!=0 or bundle['num_clauses']!=len(set(points)):raise ValueError((l,enc,bundle,v))
   out['nonempty_unsat']+=1
  bundle=b.build_signed_bundle(l,[],enc)
  v=b.verify_bound_bundle(bundle,'./check')
  if bundle['result']!='SAT' or v.get('error_code')!='W98_ERR_EMPTY_PRIME_POOL': raise ValueError((l,enc,v))
  out['empty_sat_fail']+=1
print(json.dumps(out))"""
 proc=subprocess.run([sys.executable,'-B','-c',script,json.dumps(periods)],cwd=p,check=True,capture_output=True,text=True)
 patched=json.loads(proc.stdout)
 f=p/'w98_compact_amo_binder.py'
 f.write_text(f.read_text().replace('if not primes:\n        return False, "W98_ERR_EMPTY_PRIME_POOL", None','if not primes:\n        return (False, "W98_ERR_EMPTY_PRIME_POOL", None) if points else (True, "", 0)'))
 script=script.replace("if bundle['result']!='SAT' or v.get('error_code')!='W98_ERR_EMPTY_PRIME_POOL':", "if bundle['result']!='SAT' or v.get('status')!='PASS' or v.get('crt_m')!=0:").replace("out['empty_sat_fail']+=1","out['empty_sat_pass']+=1")
 patched_both=json.loads(subprocess.run([sys.executable,'-B','-c',script,json.dumps(periods)],cwd=p,check=True,capture_output=True,text=True).stdout)
 print(json.dumps({'periods':periods,'old_rejections':old,'gcd_only_patch':patched,'both_patches':patched_both},indent=2))
