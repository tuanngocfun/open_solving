import json,subprocess,sys,tempfile,pathlib
g=pathlib.Path('/tmp/w104audit/source/w104_hardened_verifier_v3_1.py')
scope='UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL'
cases={
 'single_witness_not_upper_bound':dict(scope=scope,grid_shape=[2,2],centers=[5],base_primes=[],K=0,witness_center_residues=[0],alternative_Q=[],B_topK=0,strict_ok=True),
 'unbound_empty_pool':dict(scope=scope,grid_shape=[2,2],centers=[],base_primes=[],candidate_pool=[],K=0,B_topK=0,strict_ok=True,L=12),
 'witness_false_strict':dict(scope=scope,grid_shape=[1,1],centers=[],base_primes=[],K=1,witness_center_residues=[],alternative_Q=[5],B_topK=1,strict_ok=True),
}
out={}
with tempfile.TemporaryDirectory() as tmp:
 for name,d in cases.items():
  p=pathlib.Path(tmp)/'cert.json';p.write_text(json.dumps(d))
  r=subprocess.run([sys.executable,'-BO',str(g),'--mode','topk',str(p)],capture_output=True,text=True)
  out[name]={'input':d,'returncode':r.returncode,'result':json.loads(r.stdout) if r.stdout else r.stderr}
print(json.dumps(out,indent=2))
