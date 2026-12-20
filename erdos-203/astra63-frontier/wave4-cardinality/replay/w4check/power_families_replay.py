import sys,json
from pathlib import Path
from itertools import accumulate
p=Path(__file__).resolve().parent.parent/'w3audit/power_replay.py'
s=p.read_text().split('\nfor key,kind,claimed,n')[0];sys.argv.append('--reuse-pinned-730'); env={'__file__':str(p)}
exec(compile(s,str(p),'exec'),env)
f,ns,d,root,F,raw40,S=(env[k] for k in ('f','ns','d','root','F','raw40','S'))
sys.path.insert(0,str(root/'wave2_audit'))
from split_linear import max_split
extra125=tuple(sorted(map(tuple,json.loads((d/'census/extra_allgroups_125k.json').read_text())))); assert len(extra125)==len({p for p,e in extra125})==4951
raw125=env['exact_tail'](f.fl,125000)[0]; th125={k:min(F(9,10)*raw40[k],raw125[k]) for k in raw40}
bank125=(f.finite_profiles(extra125),f.tails_for(th125),ns['translate_tails'](th125),f.profile(37,36),ns['prior']())
w=root/'w4input/erdos203_wave4_master_release/manifests'
a=json.loads((w/'sq_4th_125k_manifest.json').read_text())['branches']; b=json.loads((w/'power_6_12_125k_manifest.json').read_text())['branches']
groups=[(key,v,key.rsplit('_',1)[0],env['bankargs'] if key.endswith('100k') else bank125) for key,v in a.items()]+[(key,v,'sixth' if key=='sixth_power' else key,bank125) for key,v in b.items()]
for key,v,kind,bank in groups:
 rows=v['all_configs']; cs={(tuple(u['rep']),u['t37']) for u in rows}
 if kind in ('square_noncube','fourth_noncube'):
  q=2 if kind=='square_noncube' else 4; expected={((0,3,r,9,0),t) for r in range(0,12,q) for t in range(0,12,q)}
 elif kind=='sixth': expected={((0,3,0,9,0),None),((0,3,6,9,0),None)}
 else: assert kind=='twelfth6';expected={((0,3,0,9,0,0),None)}
 assert cs==expected and len(cs)==len(rows) and min(u['rank_lo'] for u in rows)==v['rank_lo']==v['LB']-1
 ns['max_splits']=lambda rows,N:max_split([list(accumulate(sorted(g,reverse=True)[:N],initial=0)) for g in rows],N,S)
 for u in rows:
  prob=ns['SliceProblem'](*ns['build_branch_data'](kind,tuple(u['rep']),u['t37'],*bank),12)
  w=u['weights']; ints=w['slice_mass_integers']
  assert sum(ints)==w['normalizer_sum']>0 and min(ints)>=0
  assert [list(l) for l in prob.slice_labels]==w['slice_labels'] and list(prob.slice_base_totals)==w['slice_base_totals']
  for N,K in ((u['rank_lo'],'at_lo'),(u['rank_lo']+1,'at_hi')):
   z,split=prob.exact_at_N(ints,N);assert [z,split]==u[K],(key,u['rep'],u['t37'],N,z,split)
 print('PASS',key,len(cs),'lower bound',v['LB'],'binding',v['at_lo'],flush=True)
