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
a['run_cpp_kernel'].__globals__['KERNEL_BIN']=r/'w32audit/out/midregen/kernel'
cache=({},{},{})
S=10**24
cv=runpy.run_path(str(p/'out/moments/verify_coefficients.py'))
d=F(3,20)
for q in map(int,sys.argv[1:] or sorted(ref)):
 start=time.monotonic()
 data=scope['compute_head_modelb_mr'](q,385,30_000_000,5000,rho); surv,stats=data[-2:]
 off,cross,count,mix,mt,deep=a['run_cpp_kernel'](q,surv,rho,scope,*cache)
 ex=ref[q]; dif={k:(stats[k],ex['stats'][k]) for k in ('n_gen','n_adm','n_bad','n_surv') if stats[k]!=ex['stats'][k]}
 if off!=int(ex['m2_decomposition']['off_mb_hi']['exact_S']):dif['off_mb_hi']=(off,ex['m2_decomposition']['off_mb_hi'])
 if dif: raise RuntimeError(str(dif))
 if not (0<=mt<=mix and 0<=deep and 0<=cross and cross+mix+deep<=off):raise RuntimeError('invalid partition')
 A,Ap,B0,sa,sp,nb=cv['coefficients'](q,d);D=A-Ap;b=F(1,q*q)/(1-d)
 C0,w0=cv['mix_opt'](q,d,A,Ap,B0,sa,sp,b)
 C02,w2=cv['mix_opt'](q,d,A,Ap,B0,sa,sp,b*F(q-1,q))
 st,c=cv['coeff_verify'](q,d,A,Ap,C0,B0,b)
 st2,c2=cv['coeff_verify'](q,d,A,Ap,C02,B0,b*F(q-1,q))
 B=q*q*B0; C=q*C0; E=q*(C0-C02)
 if not (0<B<=A and 0<C<=A and D>0 and 0<E<=C):raise RuntimeError('rates')
 gain1=F(q*q,2)*D*cross
 gain2=F(q*q,2)*((A-C)*mix+E*mt+(A-B)*deep)
 floor1=gain1.numerator//gain1.denominator;floor2=gain2.numerator//gain2.denominator
 floorT=(gain1+gain2).numerator//(gain1+gain2).denominator
 dem=ex['m2_decomposition'];val=lambda k:int(dem[k]['exact_S'])
 full=val('tail_rem_e_gt_cutoff_plus_d2rem')+off
 no=val('q_pg_hi_pre_sxs')-val('comb_mb_all_save_lo')
 if full>no: raise RuntimeError(f'{q} base selected no-diag not full replacement')
 print(json.dumps(dict(q=q,**{k:stats[k] for k in ('n_gen','n_adm','n_bad','n_surv')},off_mb_hi_S=off,cross_unit_hi_S=cross,cross_unit_count_ordered=count,mixed_S=mix,mixed_transverse_S=mt,deep_S=deep,A=str(A),D=str(D),C_mix=str(C),E_mixed=str(E),B=str(B),ordinary_checks=c,transverse_checks=c2,saving_D_floor_S=floor1,saving_mix_deep_floor_S=floor2,saving_combined_floor_S=floorT,exact_saving_S=str(gain1+gain2),full_M2_hi_S=full,no_diag_M2_hi_S=no,time_ms=int((time.monotonic()-start)*1000))),flush=True)
