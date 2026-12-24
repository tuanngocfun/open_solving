from fractions import Fraction as F
import json, pathlib, itertools, statistics
base=pathlib.Path(__file__).resolve().parents[2]/'src'
a,b=[json.loads(next((base/f'w{n}').glob('**/*matrix.json')).read_text()) for n in (45,46)]
def k(r): return r['label'],r['L'],r['cut']
def f(r,n):return F(r[n+'_str'])
def ck(x,msg):
 if not x: raise ValueError(msg)
def index(d):
 m=d['metadata'];keys=set(itertools.product(m['cores'],m['benchmarks'],m['cuts']))
 t={k(r):r for r in d['results']}
 ck(len(t)==len(d['results']) and set(t)==keys,'missing or duplicate keys')
 for r in t.values():
  if r['timed_out']:continue
  ck(f(r,'res_min')==min(f(r,'res_core'),f(r,'res_w38')),'res min')
  ck(f(r,'tot_joint_full')==f(r,'known_exact')+f(r,'res_min'),'sum')
  ck(f(r,'margin')==1-f(r,'tot_joint_full'),'margin')
 print('unique complete cartesian',len(t),'completed',sum(not r['timed_out'] for r in t.values()),'timedout',sum(bool(r['timed_out']) for r in t.values()))
 return t
A,B=index(a),index(b)
common=A.keys()&B.keys();print('common',len(common),'previously completed',sum(not A[k]['timed_out'] for k in common),'old timeouts recovered',sum(A[k]['timed_out'] and not B[k]['timed_out'] for k in common))
print('old-only', len(A.keys()-B.keys()), 'new-only',len(B.keys()-A.keys()))
for key in sorted(common):
 x,y=A[key],B[key]
 ck(x['n_known']==y['n_known'] and x['M_parts']==y['M_parts'],'normalizer mismatch')
 if x['timed_out']:continue
 for n in ['cv_min','cv_max','res_w38','res_core','res_min','known_exact','gain_exact','tot_joint_full','margin']:
  ck(f(x,n)==f(y,n),f'fraction differs {key} {n}')
 print('matched',key,'total s',x['total_s'],y['total_s'],'cpp s',x['cpp_s'],y['cpp_s'],'new queries',x['n_new_q'],y['n_new_q'])
deltas=[]
for L,cut in itertools.product(b['metadata']['benchmarks'],b['metadata']['cuts']):
 group=[r for r in B.values() if r['L']==L and r['cut']==cut]
 prev=A['C9_41_73_17',L,cut]
 for r in group:
  d=f(prev,'tot_joint_full')-f(r,'tot_joint_full')
  ck(d==F(r['delta_vs_w45_C9_41_73_17_str']),'delta incorrect')
 winners=sorted(group,key=lambda r:f(r,'tot_joint_full'))
 w=winners[0]; gap=f(winners[1],'tot_joint_full')-f(w,'tot_joint_full');delta=f(prev,'tot_joint_full')-f(w,'tot_joint_full');deltas.append(delta)
 print(L,cut,w['label'],'bound',f(w,'tot_joint_full'),'delta',delta,'gap to second',gap,'gain percentpoints',float(delta)*100)
print('improvement range',min(deltas),max(deltas),float(min(deltas)),float(max(deltas)))
for line in b['g720_c10_c11_winners_vs_w45_c9']:
 r=B[line['core'],line['L'],line['cut']]
 ck(F(line['delta_vs_w45_C9_41_73_17_str'])==F(r['delta_vs_w45_C9_41_73_17_str']),'winner delta')
print('PASS')
