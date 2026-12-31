import itertools as it, json, subprocess, tempfile, sys, pathlib, random
src=pathlib.Path(sys.argv[1]).resolve() if len(sys.argv)>1 else pathlib.Path.cwd()
sys.path.insert(0,str(src))
import w98_rup_lrat_checker as py
def sat(f,n):
 return any(all(any(a[abs(l)-1] == (l>0) for l in c) for c in f) for a in it.product([False,True],repeat=n))
def dimacs(f,n):
 return f'p cnf {n} {len(f)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in f)
def proof(f):
 active={frozenset(c):i+1 for i,c in enumerate(f)}
 if frozenset() in active:return f'{len(f)+1} 0 {active[frozenset()]} 0\n'
 cid=len(f); steps=[]
 while True:
  added=False
  for a,b in it.combinations(tuple(active),2):
   for x in a:
    if -x not in b:continue
    r=(a-{x})|(b-{-x})
    if r in active or any(-y in r for y in r):continue
    cid+=1;steps.append(f'{cid} '+''.join(f'{l} ' for l in sorted(r)) + f'0 {active[a]} {active[b]} 0')
    active[r]=cid;added=True
    if not r:return '\n'.join(steps)+'\n'
  if not added:return None
def main():
 rng=random.Random(203); cases=[]; metrics={'sat':0,'unsat':0,'resolution_steps':0,'satisfiable_empty_hint_probes':0,'proofs_passed_both':0,'parity_mismatches':0}
 with tempfile.TemporaryDirectory() as td:
  td=pathlib.Path(td); binary=td/'checker'
  subprocess.run(['g++','-O2','-std=c++17','-Wall','-Wextra',str(src/'w98_rup_lrat_checker.cpp'),'-o',str(binary)],check=True)
  def run(di,p):
   a=py.verify_rup_proof(di,p)
   (td/'cnf').write_text(di);(td/'proof').write_text(p)
   b=json.loads(subprocess.run([str(binary),str(td/'cnf'),str(td/'proof')],capture_output=True,text=True).stdout)
   if a!=b: metrics['parity_mismatches']+=1;cases.append({'dimacs':di,'proof':p,'python':a,'cpp':b})
   return a,b
  pool=[tuple(v*s for v,s in enumerate(c,1) if s) for c in it.product((-1,0,1),repeat=2)]
  families=[(2,[c for i,c in enumerate(pool) if mask>>i&1]) for mask in range(512)]
  pool3=[tuple(v*s for v,s in enumerate(c,1) if s) for c in it.product((-1,0,1),repeat=3)]
  families += [(3,rng.sample(pool3,rng.randint(1,15))) for _ in range(200)]
  for n,f in families:
   s=sat(f,n); p=proof(f); di=dimacs(f,n)
   if (p is None)!=s:raise RuntimeError(('oracle disagreement',f,p,s))
   if not s:
    metrics['unsat']+=1;metrics['resolution_steps']+=len(p.splitlines())
    a,b=run(di,p)
    if a['status']!='PASS' or b['status']!='PASS':raise RuntimeError(('invalid resolution result',f,p,a,b))
    metrics['proofs_passed_both']+=1
   else:
    metrics['sat']+=1
    for _ in range(4):
     if not f:continue
     hs=[rng.randrange(1,len(f)+1) for _ in range(rng.randrange(1,5))]
     p=f'{len(f)+1} 0 '+ ' '.join(map(str,hs))+' 0\n'
     a,b=run(di,p)
     if a['status']=='PASS' or b['status']=='PASS':raise RuntimeError(('false entailment',f,p,a,b))
     metrics['satisfiable_empty_hint_probes']+=1
  print(json.dumps({'metrics':metrics,'mismatches':cases},indent=2))
if __name__=='__main__':main()
