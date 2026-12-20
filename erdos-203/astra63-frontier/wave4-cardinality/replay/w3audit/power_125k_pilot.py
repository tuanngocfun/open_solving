import sys
from math import floor
from itertools import accumulate
from pathlib import Path
# Retain only loader and verify old census SHA, not the main 100k score loop.
rr=Path(__file__).with_name('power_replay.py')
cc=rr.read_text()
assert cc.count('\nfor key,kind,claimed,n')==1
sys.argv.append('--reuse-pinned-730')
exec(compile(cc.split('\nfor key,kind,claimed,n')[0],str(rr),'exec'),globals())
sys.path.insert(0,str(root/'wave2_audit'))
from split_linear import max_split
old_uniform=json.loads((d/'manifests/allgroups_100k_summary.json').read_text())['square_noncube']
square_prob=ns['SliceProblem'](*ns['build_branch_data']('square_noncube',tuple(old_uniform['worst_rep']),old_uniform['worst_t37'],*bankargs),12)
u=next(j for j in manifest['branches']['square_noncube']['by_m']['12']['all_configs'] if j['rep']==old_uniform['worst_rep'] and j['t37']==old_uniform['worst_t37'])
assert 'weights' not in u
print('square_missing_witness_uniform_100k',u['rep'],u['t37'],'original reported phase rank',u['rank_lo'], 'reprice 3782',square_prob.exact_at_N(square_prob.slice_base_totals,3782),flush=True)
extra125=tuple(sorted(tuple(x) for x in json.loads((d/'census/extra_allgroups_125k.json').read_text())))
assert len(extra125)==len({p for p,e in extra125})==4951
raw125=exact_tail(f.fl,125000)[0]
th125={k:min(F(9,10)*raw40[k],raw125[k]) for k in raw40}
for (j,g),z in th125.items():
 if j==0: assert (600000+1)*z>=1
 else: assert g*(600000+1)**6*z.numerator**7>=z.denominator**7
print('125k threshold guards',len(th125),'PASS; input census reused, not recounted',flush=True)
bank125=(f.finite_profiles(extra125),f.tails_for(th125),ns['translate_tails'](th125),f.profile(37,36),ns['prior']())
for family,kind in [('twelfth6','twelfth6'),('sixth_power','sixth')]:
 for u in manifest['branches'][family]['by_m']['12']['all_configs']:
  prob=ns['SliceProblem'](*ns['build_branch_data'](kind,tuple(u['rep']),u['t37'],*bank125),12)
  w=u['weights'];ints=w['slice_mass_integers']
  assert sum(ints)==w['normalizer_sum'] and min(ints)>=0
  assert [list(l) for l in prob.slice_labels]==w['slice_labels'] and list(prob.slice_base_totals)==w['slice_base_totals']
  saved=ns['max_splits'];pref=None
  def capture(rows,N):
   global pref
   pref=[list(accumulate(sorted(g,reverse=True)[:N],initial=0)) for g in rows]
   return max_split(pref,N,S)
  ns['max_splits']=capture
  cap=18000
  z,_=prob.exact_at_N(ints,cap)
  ns['max_splits']=saved
  assert z>=S*S and pref is not None
  l,h=0,cap
  while h-l>1:
   mid=(l+h)//2
   if max_split(pref,mid,S)[0]<S*S:l=mid
   else:h=mid
  print(family,u['rep'],'new rank',l,'at rank',max_split(pref,l,S),'next',max_split(pref,h,S),'frozen 100k rank',u['rank_lo'],'baseline exact at 100k rank',max_split(pref,u['rank_lo'],S),flush=True)
