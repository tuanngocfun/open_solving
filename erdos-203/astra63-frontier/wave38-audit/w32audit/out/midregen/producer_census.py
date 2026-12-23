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
for q in map(int,sys.argv[1:] or sorted(ref)):
 data=scope['compute_head_modelb_mr'](q,385,30_000_000,5000,rho); surv,stats=data[-2:]
 row=dict(q=q,**{k:stats[k] for k in ('n_gen','n_adm','n_bad','n_surv')})
 row['sha256_survivors']=hashlib.sha256(json.dumps(sorted((p,e,i) for p,e,i,*_ in surv),separators=(',',':')).encode()).hexdigest()
 print(json.dumps(row),flush=True)
