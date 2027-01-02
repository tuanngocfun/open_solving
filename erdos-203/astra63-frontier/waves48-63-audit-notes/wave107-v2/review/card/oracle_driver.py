import replay as r
import subprocess
from fractions import Fraction as F
from pathlib import Path
rows=r.load_verified_pool()
anchors=r.pick(rows,small_pct=r.SMALL_PCT,large_count=r.LARGE_COUNT)
assert all(p in rows for ps in anchors.values() for p in ps)
assert all(x<q for q,x in r.inflation_factors(anchors).items())
print('anchor check',len(anchors),sum(map(len,anchors.values())))
upper,local=r.odd_caps_cap(rows,anchors)
assert all(x<q for q,x in upper.items())
for name,params in [('pure',{}),('noncube',dict(fl=upper,local=local,tail_multiplier=F(r.CAP+1,r.CAP))),('cube',dict(fl=upper,local=local,tail_multiplier=F(r.CAP+1,r.CAP),cube=True,cases=list(r.cube_measures(rows))))]:
    outcomes=[]
    for rep,prefix,tails,tf in r.build_cap(rows,anchors,r.BUDGET,**params):
        raw='\n'.join([str(r.BUDGET)]+[' '.join(map(str,p)) for p in prefix])+'\n'
        z=subprocess.check_output([__import__('os').environ['W107_ALLOC_ORACLE']],input=raw,text=True)
        bound=F(int(z.split()[0]),r.SCALE**2)
        outcomes.append(bound)
        print(name,rep,z.strip(),bound,flush=True)
    print(name,'MAX',max(outcomes),'cases',len(outcomes),flush=True)
