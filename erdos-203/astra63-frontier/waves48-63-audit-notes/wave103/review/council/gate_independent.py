import itertools, math, json, importlib.util
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'input'
spec=importlib.util.spec_from_file_location('v',root/'w103_hardened_verifier_v3.py')
v=importlib.util.module_from_spec(spec); spec.loader.exec_module(v)
cnt=0
for n in range(2,20):
 s=math.isqrt(n)+1
 for ps in ((5,11),(7,17),(5,7,19)):
  vals=[2**(i//s)*3**(i%s) for i in range(n)]
  fibers={p:[{i for i,x in enumerate(vals) if x%p==r} for r in range(p)] for p in ps}
  for k in range(1,len(ps)+1):
   for cs in itertools.combinations(ps,k):
    B=0
    for a in itertools.product(*(fibers[p]+[set()] for p in cs)):
     U=set().union(*a)
     B=max(B,len(U)+sum(max(len(z-U) for z in fibers[p]) for p in ps if p not in cs))
    res=v.compute_fan_bound_exact_python(ps,cs,n)
    if B!=res['B_direct']:raise ValueError((n,ps,cs,B,res))
    cnt+=1
print(json.dumps({'status':'PASS','independent_cases':cnt}))
