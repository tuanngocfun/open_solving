from pathlib import Path
from fractions import Fraction as F
import sys,json,runpy,time
r=Path.cwd(); p=r/'w29audit'; prior=r/'w28audit/deliver/prior_w21'; bundles=r/'w28audit/bundles/wave28'; src=p/'Wave30/track2_prefix/w30_s4_scale.py'; source=src.read_text(); old='if vq == 1:\n            u_q, v_q, _ = mb.get_direction_at_prime_power(p, e, q, 1)\n        else:\n            u_q, v_q = 0, 0';new='u_q, v_q, _ = mb.get_direction_at_prime_power(p, e, q, 1)'
if source.count(old)!=1: raise RuntimeError('source mismatch')
source=source.replace(old,new).replace('need(len(parts) == 3,','need(len(parts) == 6,').replace('return int(parts[0]), int(parts[1]), int(parts[2])','return tuple(map(int,parts))').replace('need(r < 128,','need(r < 256,')
a={'__name__':'local_replay'};exec(compile(source,str(src),'exec'),a)
for name in ('w17a01_heavy16_m385.py','w15b03_heavy16.py','w21a02_modelb_heavy16.py'):
 f=next(prior.rglob(name)); sys.path.insert(0,str(f.parent))
source=bundles/'w28b01_q43_47_53_modelb_100m.py'; scope={'__name__':'replay_s4'}; exec(compile(source.read_text(),str(source),'exec'),scope)
rho={(v['A'],v['B']):F(v['rho_exact']) for v in json.loads((prior/'w17audit/deliver/rho_table.json').read_text())['buckets'].values()}
ref={}
for file in sorted((r/'w28audit/bundles/wave27').glob('w27b0[123]*results.json')):
 for row in json.loads(file.read_text())['rows']:ref[row['q']]=row

import hashlib
from math import gcd
aff=scope['aff'];mb=scope['mb']
def check_dir(p,e,r,u,v,m):
 if m==1:
  if (u,v)!=(0,0):raise RuntimeError('nontrivial absent factor')
  return
 if not (0<=u<m and 0<=v<m and gcd(gcd(u,v),r)==1):raise RuntimeError('nonprimitive direction')
 a,b=pow(2,e//m,p),pow(3,e//m,p)
 if u==1 and pow(a,m//r,p)!=1 and pow(a,v,p)==b:return
 if v==1 and pow(b,m//r,p)!=1 and pow(b,u,p)==a:return
 raise RuntimeError((p,e,r,u,v,m))
for q in map(int,sys.argv[1:] or sorted(ref)):
 data=scope['compute_head_modelb_mr'](q,385,30_000_000,5000,rho); surv,stats=data[-2:]
 row=dict(q=q,**{k:stats[k] for k in ('n_gen','n_adm','n_bad','n_surv')})
 row['sha256_survivors']=hashlib.sha256(json.dumps(sorted((p,e,i) for p,e,i,*_ in surv),separators=(',',':')).encode()).hexdigest()
 ndirs=0
 for p,e,i,a,b,fac,oddw in surv:
  for r,kmax in ((2,4),(3,2)):
   m,u,v=aff.normalize_grad(aff.get_gradient(p,e,r,kmax));check_dir(p,e,r,u,v,m);ndirs+=1
  for r,k in [(q,1)]+[(r,k) for r,k in fac if r>=5]:
   u,v,m=mb.get_direction_at_prime_power(p,e,r,k);check_dir(p,e,r,u,v,m);ndirs+=1
 row['verified_gradient_count']=ndirs
 print(json.dumps(row),flush=True)
