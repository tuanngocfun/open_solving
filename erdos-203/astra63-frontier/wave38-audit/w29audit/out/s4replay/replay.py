from pathlib import Path
from fractions import Fraction as F
import runpy,sys,json
r=Path.cwd(); p=r/'w29audit'; prior=r/'w28audit/deliver/prior_w21'; bundles=r/'w28audit/bundles/wave28'; a=runpy.run_path(str(p/'Wave30/track2_prefix/w30_s4_scale.py'))
for name in ('w17a01_heavy16_m385.py','w15b03_heavy16.py','w21a02_modelb_heavy16.py'):
 f=next(prior.rglob(name)); sys.path.insert(0,str(f.parent))
source=bundles/'w28b01_q43_47_53_modelb_100m.py'; scope={'__name__':'replay_s4'}; exec(compile(source.read_text(),str(source),'exec'),scope)
rho={(v['A'],v['B']):F(v['rho_exact']) for v in json.loads((prior/'w17audit/deliver/rho_table.json').read_text())['buckets'].values()}; expected=json.load(open(p/'Wave30/track2_prefix/w30_s4_results.json'))['cutoff_100m']['results']; a['run_cpp_kernel'].__globals__['KERNEL_BIN']=p/'out/s4replay/kernel'; cache=({},{},{})
for q in map(int,sys.argv[1:] or expected.keys()):
 data=scope['compute_head_modelb_mr'](q,385,100_000_000,5000,rho); surv,stats=data[-2:]; off,cross,count=a['run_cpp_kernel'](q,surv,rho,scope,*cache); ex=expected[str(q)]; actual={'n_gen':stats['n_gen'],'n_adm':stats['n_adm'],'n_bad':stats['n_bad'],'n_surv':stats['n_surv'],'off_mb_hi_S':str(off),'cross_unit_hi_S':str(cross),'cross_unit_count_ordered':count}; dif={k:(v,ex[k]) for k,v in actual.items() if v!=ex[k]}; print(q,actual,'PASS' if not dif else dif,flush=True); 
 if dif: raise SystemExit(1)
