from pathlib import Path
from fractions import Fraction as F
import sys,json
r=Path.cwd(); p=r/'w29audit'; prior=r/'w28audit/deliver/prior_w21'; bundles=r/'w28audit/bundles/wave28'; src=p/'Wave30/track2_prefix/w30_s4_scale.py'; source=src.read_text(); old='if vq == 1:\n            u_q, v_q, _ = mb.get_direction_at_prime_power(p, e, q, 1)\n        else:\n            u_q, v_q = 0, 0';new='u_q, v_q, _ = mb.get_direction_at_prime_power(p, e, q, 1)';
if source.count(old)!=1: raise RuntimeError('source mismatch')
source=source.replace(old,new).replace('need(len(parts) == 3,','need(len(parts) == 6,').replace('return int(parts[0]), int(parts[1]), int(parts[2])','return tuple(map(int,parts))');a={'__name__':'local_replay'};exec(compile(source,str(src),'exec'),a)
for name in ('w17a01_heavy16_m385.py','w15b03_heavy16.py','w21a02_modelb_heavy16.py'):
 f=next(prior.rglob(name)); sys.path.insert(0,str(f.parent))
source=bundles/'w28b01_q43_47_53_modelb_100m.py'; scope={'__name__':'replay_s4'}; exec(compile(source.read_text(),str(source),'exec'),scope)
rho={(v['A'],v['B']):F(v['rho_exact']) for v in json.loads((prior/'w17audit/deliver/rho_table.json').read_text())['buckets'].values()};e=json.load(open(p/'Wave30/track2_prefix/w30_s4_results.json'))['cutoff_100m']['results']; j=json.load(open(p/'Wave30/track2_prefix/w30_s3_results_100m.json')); print(j.keys(),file=sys.stderr); lower=j['run']['stages']; e.update(lower); cs={str(x['q']):x for x in json.load(open(p/'out/moments/coefficients.json'))['results']}; a['run_cpp_kernel'].__globals__['KERNEL_BIN']=p/'out/mixed_pricing/kernel'; cache=({},{},{})
S=10**24
for q in map(int,sys.argv[1:] or sorted(e,key=int)):
 data=scope['compute_head_modelb_mr'](q,385,100_000_000,5000,rho); surv,stats=data[-2:]; off,cross,count,mix,mt,deep=a['run_cpp_kernel'](q,surv,rho,scope,*cache); ex=e[str(q)]; actual={'n_gen':stats['n_gen'],'n_adm':stats['n_adm'],'n_bad':stats['n_bad'],'n_surv':stats['n_surv'],'off_mb_hi_S':str(off),'cross_unit_hi_S':str(cross),'cross_unit_count_ordered':count}; dif={k:(v,ex[k]) for k,v in actual.items() if k in ex and str(v)!=str(ex[k])};
 if dif: raise RuntimeError(str(dif))
 if not (0<=mt<=mix and 0<=deep and cross+mix+deep<=off): raise RuntimeError('invalid partition')
 c=cs[str(q)]; A,B,C,E=map(F,(c['A'],c['B'],c['C_mix'],c['E_mixed'])); gain=F(q*q,2)*((A-C)*mix+E*mt+(A-B)*deep); print(json.dumps(dict(q=q,**actual,mixed_S=mix,mixed_transverse_S=mt,deep_S=deep,new_save_floor_S=gain.numerator//gain.denominator,exact_gain_S=str(gain))),flush=True)
