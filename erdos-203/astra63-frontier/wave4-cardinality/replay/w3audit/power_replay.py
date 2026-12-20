import json,sys,types
from pathlib import Path
root=Path(__file__).resolve().parent.parent
d=root/'w3input/erdos203_wave3_release'
bp=d/'builders/power_reweighted_100k.py'
if '--reuse-pinned-730' in sys.argv:
    # Archived rows are used only after the unchanged baseline code checks
    # their previously pinned count/hash and functional order assertions.
    rows5091=json.loads((d/'certificates/cert_cube_5091.json').read_text())['real_rows']
    old730={int(x['p']):x['e'] for x in rows5091 if 35000<x['e']<=40000}
    fp=root/'mod3_release/publish/replay/mod144/frontier_base.py'
    baseline=fp.read_text()
    needle='known_extra=dict(more(EEXT))'
    assert baseline.count(needle)==1
    module=types.ModuleType('frontier_base')
    module.__file__=str(fp)
    module.__dict__['_old730']=old730
    sys.modules[module.__name__]=module
    exec(compile(baseline.replace(needle,'known_extra=_old730'),str(fp),'exec'), module.__dict__)
# Use weight-to-cap routines only. No builder CLI and no optimizer is invoked.
source=bp.read_text().replace("BASE = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')",f'BASE = Path({str(root/"mod3_release")!r})').replace("OUT_DIR.mkdir(parents=True, exist_ok=True)","pass")
ns={'__name__':'wave3_power_replay','__file__':str(bp)}
exec(compile(source,str(bp),'exec'),ns)
f,exact_tail,F,S=map(ns.__getitem__,['f','exact_tail','F','S'])
manifest=json.loads((d/'manifests/power_reweighted_100k.json').read_text())
extra=tuple(sorted(tuple(x) for x in json.loads((d/'census/extra_allgroups_100k.json').read_text())))
assert len(extra)==len({p for p,e in extra})==3037
raw40=exact_tail(f.fl,40000)[0];raw100=exact_tail(f.fl,100000)[0]
th={k:min(F(9,10)*raw40[k],raw100[k]) for k in raw40}
bankargs=(f.finite_profiles(extra),f.tails_for(th),ns['translate_tails'](th),f.profile(37,36),ns['prior']())
for key,kind,claimed,n in [('twelfth6','twelfth6',11394,1),('sixth_power','sixth',8599,2),('fourth_noncube','fourth_noncube',5855,9),('square_noncube','square_noncube',3783,36)]:
 m=manifest['branches'][key]['by_m']['12']
 cases=m['all_configs'];assert len(cases)==len({(tuple(u['rep']),u['t37']) for u in cases})==n
 rr=[]
 for u in cases:
  w=u.get('weights')
  if w is None:
   if u['rep']==m['worst_rep'] and u['t37']==m['worst_t37']:w=m['worst_weights']
   else:continue
  prob=ns['SliceProblem'](*ns['build_branch_data'](kind,tuple(u['rep']),u['t37'],*bankargs),12)
  ints=w['slice_mass_integers']
  assert sum(ints)==w['normalizer_sum'] and min(ints)>=0
  assert [list(l) for l in prob.slice_labels]==w['slice_labels'] and list(prob.slice_base_totals)==w['slice_base_totals']
  got=prob.exact_at_N(ints,u['rank_lo']);assert list(got)==u['at_lo'];assert got[0]<S*S
  v=prob.exact_at_N(ints,claimed-1);assert v[0]<S*S
  rr.append((v,u['rep'],u['t37']))
 print(key,'archive LB',m['LB'],'text LB',claimed,'EXACT CASES',len(rr),'/',n,'text target worst',max(rr),flush=True)
