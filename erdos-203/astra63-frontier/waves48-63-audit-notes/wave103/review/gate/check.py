import importlib.util, itertools, math, pathlib, json, subprocess, sys, tempfile
root=pathlib.Path('/tmp/w103audit/input')
spec=importlib.util.spec_from_file_location('v',root/'w103_hardened_verifier_v3.py')
v=importlib.util.module_from_spec(spec); spec.loader.exec_module(v)
def refs(ps,cs,n):
    s=math.isqrt(n)+1
    vals=[(2**(i//s)*3**(i%s)) for i in range(n)]
    f={p:[frozenset(j for j,a in enumerate(vals) if a%p==r) for r in sorted(set(a%p for a in vals))] for p in ps}
    H=sum(max(map(len,g)) for g in f.values())
    center_choices=[g+[frozenset()] for p,g in f.items() if p in cs]
    B=max(len(u)+sum(max(len(x-u) for x in f[p]) for p in ps if p not in cs) for a in itertools.product(*center_choices) for u in [frozenset().union(*a)])
    actual=max(len(frozenset().union(*a)) for a in itertools.product(*(f[p]+[frozenset()] for p in ps)))
    return H,B,actual
cases=0; strict=0
for pset in [(5,7),(5,13),(7,11,13),(5,7,13),(5,7,11,13)]:
 for n in range(1,18):
  for k in range(len(pset)+1):
   for cs in itertools.combinations(pset,k):
    H,B,actual=refs(pset,cs,n)
    py=v.compute_fan_bound_exact_python(pset,cs,n)
    if (py['H'],py['B_direct'])!=(H,B) or B<actual:raise RuntimeError((pset,n,cs,H,B,actual,py))
    # every eighth case independently compare native CLI
    if cases%8==0:
      cli=json.loads(subprocess.check_output(['/tmp/w103audit/fan','--primes',','.join(map(str,pset)),'--center',','.join(map(str,cs)) or 'NONE','--n',str(n),'--json']))
      if (cli['H'],cli['B_direct'])!=(H,B):raise RuntimeError(cli)
    cases+=1;strict+=B<n
# exact small-GCD universe with complete factor list from trial division
gcd_cases=0
for L in range(1,121):
 G=math.gcd(2**L-1,3**L-1)
 q=G;f=[];p=2
 while p*p<=q:
  if q%p==0:
   e=0
   while q%p==0:q//=p;e+=1
   f.append(f'{p}:{e}')
  p+=1
 if q>1:f.append(f'{q}:1')
 # executable computation independently compare decimal
 x=json.loads(subprocess.check_output(['/tmp/w103audit/gcd','--compute',str(L)]))
 if int(x['gcd_decimal'])!=G:raise RuntimeError((L,G,x))
 gcd_cases+=1
print(json.dumps(dict(status='PASS',cases=cases,cpp_sample_count=(cases+7)//8,strict_cases=strict,gcd_cases=gcd_cases),indent=2))
