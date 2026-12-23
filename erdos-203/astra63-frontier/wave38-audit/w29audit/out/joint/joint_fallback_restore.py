from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,sys
root=Path(sys.argv[1]); S=10**24
j=lambda p:json.loads(p.read_text())
x=j(root/'w29audit/Wave30/track3_tail_dft/w30_s9_cross_upper_tighten_results.json')
old={r['q']:r for f in (root/'w28audit/bundles/wave28').glob('w28c*_results.json') for r in j(f)['rows'] if 251<=r['q']<=499}
def ceil(x):return -((-x.numerator)//x.denominator)
def coeff(q):
 a=F(3*q,20); n=max(int(a)+1,int(2*a)); return (n-a)*F(20,17)/q/comb(n,2)
rest=[]
for r in x['rows_w27b04']:
 raw,sel=int(r['new_raw_S']),int(r['new_sel_S'])
 if raw>sel:rest.append((r['q'],raw,sel,raw-sel))
for r in x['rows_w28c']:
 q=r['q'];d=old[q]['m2_decomposition'];m2=int(d['qw_mb_hi_S'])-max(0,int(d['corr_pg_30M_lo_S'])-int(r['cross_ub30_S']))-max(int(d['comb_mb_all_save_lo_S']),int(d['diag_gen_mb_lo_S']));raw=ceil(coeff(q)*F(q*q,2)*m2);sel=int(r['sel_30_cross_S'])
 if raw>sel:rest.append((q,raw,sel,raw-sel))
 if raw<sel:raise RuntimeError('inconsistent selected/raw')
if [r[0] for r in rest]!=[211,257,317,389]:raise RuntimeError('unexpected fallback set')
add=sum(r[3] for r in rest)
if add!=428880308526562591500:raise RuntimeError('restore mismatch')
if any(r['winner']!='cross_upper' for r in x['rows_w24a03']):raise RuntimeError('unexpected Band3 fallback')
print(json.dumps({'conditional_only':True,'columns':['q','repaired_raw_S','invalid_old_selected_S','restore_S'],'fallback_restorations':rest,'total_restore_S':add,'wave30_conservative_repaired_arithmetic_S':2334455652025705833010648+add,'wave30_tight_suffix_repaired_arithmetic_S':2329474270091442137277976+add},indent=2))
