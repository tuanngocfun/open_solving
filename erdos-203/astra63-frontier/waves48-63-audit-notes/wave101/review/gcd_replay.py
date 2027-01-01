"""Independent full deterministic GMP replay; no precomputed PASS trusted."""
import concurrent.futures, hashlib, json, math, pathlib, subprocess, sys, tempfile
d=pathlib.Path(__file__).resolve().parent
src=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else d.parent/'input/w101_ge100_open397_certificates.json'
raw=src.read_bytes()
if hashlib.sha256(raw).hexdigest()!='38ca8e5ded9719caa805e2497f951b0a8a513916cdd9fadff0a9a1d7079bc5f0':raise ValueError('input hash')
rows=json.loads(raw)['certificates']; ids=[r['L'] for r in rows]
if len(set(ids))!=397 or len(ids)!=397: raise ValueError('row count')
with tempfile.TemporaryDirectory() as td:
 exe=pathlib.Path(td)/'fold'
 subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror',str(d/'gcd_finish/exact_fold.cpp'),'-lgmp','-o',str(exe)],check=True)
 def run(shard):
  part=rows[shard::6]
  lines=''.join(f"{r['L']} {math.prod(p**v for p,v in r['factors'])}\n" for r in part)
  p=subprocess.run([str(exe)],input=lines,text=True,capture_output=True,check=True)
  result=[json.loads(l) for l in p.stdout.splitlines()]
  if [r['L'] for r in result]!=[r['L'] for r in part] or any(r['matches'] is not True for r in result):raise ValueError('GCD mismatch')
  return result
 with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool: result=[r for v in pool.map(run,range(6)) for r in v]
print(json.dumps({'status':'PASS','unique_exact_gcd':len(result),'rows':sorted(result,key=lambda x:x['L'])},indent=2))
