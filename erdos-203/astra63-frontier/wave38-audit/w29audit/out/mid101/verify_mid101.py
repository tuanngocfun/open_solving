from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json
r=Path.cwd(); w=r/'w28audit/bundles/wave27'; rep={x['q']:x for x in json.loads((r/'w29audit/Wave29/scripts/reprice_w29_s2_q101_250_results.json').read_text())['rows']}; qlist=[]; result=[]
S=10**24
n=lambda x:int(x['exact_S']) if isinstance(x,dict) else int(x)
for src in sorted(w.glob('w27b0[123]*results.json')):
 for a in json.loads(src.read_text())['rows']:
  q=a['q']; qlist.append(q); d=a['m2_decomposition']; fields={k:n(d[k]) for k in ('qw_mb_hi','corr_c1_lo','corr_c2_lo','cross_c1c2_hi','corr_pg_lo','q_pg_hi_pre_sxs','comb_mb_all_save_lo','diag_gen_mb_lo','off_gen_mb_lo','off_mb_hi','tail_rem_e_gt_cutoff_plus_d2rem')}
  require=lambda cond,msg: None if cond else (_ for _ in ()).throw(RuntimeError(f'{q}: {msg}'))
  require(fields['corr_c1_lo']+fields['corr_c2_lo']-fields['cross_c1c2_hi']==fields['corr_pg_lo'],'full C1/C2 cross identity')
  require(fields['qw_mb_hi']-fields['corr_pg_lo']==fields['q_pg_hi_pre_sxs'],'corr debit')
  require(fields['q_pg_hi_pre_sxs']-fields['diag_gen_mb_lo']-fields['off_gen_mb_lo']==fields['tail_rem_e_gt_cutoff_plus_d2rem'],'tail identity')
  full=fields['tail_rem_e_gt_cutoff_plus_d2rem']+fields['off_mb_hi']; no=fields['q_pg_hi_pre_sxs']-fields['comb_mb_all_save_lo']; require(min(full,no)>=0,'nonnegative')
  # Independent brute C2 maximum over n in 2..q suffices for delta=.15; tail monotone from 2a.
  c=max(max(F(0),F(k,q)-F(3,20))/(F(17,20)*F(k*(k-1),2)) for k in range(2,q+1)); v=c*F(q*q,2)*min(full,no); actual=-(-v.numerator//v.denominator); require(actual==int(rep[q]['reprice_S']),'reprice differs')
  require(rep[q]['tag']=='EXACT_REPAIRED','fallback to incorrect source')
  if q in (157,167):require(rep[q]['details']['w28c01_dmax5000_check']['chosen_source']=='W27B-02_EXACT_REPAIRED','retry chose old defective source')
  result.append((q,full,no,actual)); print(q,'PASS',actual,'full-diag' if full<=no else 'no-diag')
expect=[q for q in range(101,200) if all(q%d for d in range(2,isqrt(q)+1))]
if qlist!=expect:raise RuntimeError('prime coverage')
print('21/21 archived positive-envelope arithmetic; total',sum(x[3] for x in result),'NOT full producer replay')
