"""Reprice Wave-4 noncube 2258 witnesses on the valid FULL odd reference."""
import json, runpy
from fractions import Fraction as F
from pathlib import Path
import sys
from functools import lru_cache
P=Path(__file__).resolve().parents[1]
z=runpy.run_path(str(P/'w3audit/noncube_fast_replay.py'))
f=z['f'];vr=z['vr']; w3=z['src']; w4=P/'w4input/erdos203_wave4_master_release'
from tail144 import exact_tail
from noncube_lift import lifted,prior
load=lambda x:json.loads(x.read_text())
old=exact_tail(f.fl,40000)[0]; fresh=exact_tail(f.fl,125000)[0]
T={k:min(F(9,10)*v,fresh[k]) for k,v in old.items()}
extra=tuple(sorted(map(tuple,load(w3/'census/extra_allgroups_125k.json'))))
assert len({p for p,e in extra})==len(extra)==4951
proj=vr['projected']; rr=[[],[],[]]
for p,e,b,t,c,lock in f.finite_profiles(extra):
    if p==37: continue
    u=proj(f.profile(p,e)); rr[b].append((u,c*F(u[0],t[0])))
def build(tt):
    l=[[],[],[]]
    for (b,g),v in tt.items():
        for u in sorted({proj(t) for t in f.primitive_type(g)}):l[b].append((u,u[0]*v))
    return l
tt=build(T)
T0={(b,g):F(*v[0]) for b,g,v in load(w3/'census/odd_tails_mixed100k_M50_Q97_H600000.json')}
assert set(T)==set(T0) and len(T)==22
assert all(T[k]<=T0[k] for k in T)
print('FULL 125k threshold <= production slot-0 coefficient on all 22 keys',sum(T[k]<T0[k] for k in T),'strict',flush=True)
for k in sorted(T): print('TYPE',k,T[k],T0[k],flush=True)
tt0=build(T0)
forms={u for G in rr+tt+tt0 for u,_ in G}
summary=load(w4/'explorations/noncube_125k_2258_summary.json')
ent=load(w3/'manifests/noncube_m12_global_manifest.json')['entries']
for law in summary['upgraded_phases']:
    idx=law['idx']
    assert (ent[idx]['rep'],ent[idx]['t37'])==(law['rep'],law['t37'])
    ent[idx]=dict(ent[idx],**{k:v for k,v in law.items() if k not in ent[idx] or k not in ('rep','t37')})
assert {(tuple(e['rep']),e['t37']) for e in ent}=={(r,t) for r in f.orbit_reps(False) for t in range(12)}
N=2257;S=10**9; bank=prior()
def sc(idx):
    e=ent[idx];r,t=tuple(e['rep']),e['t37'];W,mass=vr['build_grid_144'](r,t,bank,f,lifted)
    hits,denom=z['hitfast'](W,mass,e,forms)
    runs=[]
    for tr in (tt0,tt):
        _,pref=vr['build_group_weights_and_prefixes'](rr,tr,hits,denom,N,S)
        q=vr['max_split_linear'](pref,N,S)
        tails=tuple(max(-(-(S*v.numerator*hits[u])//(denom*v.denominator)) for u,v in g) for g in tr)
        runs.append((q,tails))
    return idx,r,t,*runs
bl=[summary['worst_phase']['idx']]
if "--rank" in sys.argv:
    def rank(idx):
        e=ent[idx]; r,t=tuple(e["rep"]),e["t37"]; W,mass=vr["build_grid_144"](r,t,bank,f,lifted)
        hits,d=z["hitfast"](W,mass,e,forms)
        _,pref=vr["build_group_weights_and_prefixes"](rr,tt,hits,d,2500,S)
        lo,hi=0,2500
        while hi-lo>1:
            mid=(hi+lo)//2
            if vr["max_split_linear"](pref,mid,S)[0]<S*S: lo=mid
            else: hi=mid
        return lo,idx,r,t,vr["max_split_linear"](pref,lo,S),vr["max_split_linear"](pref,hi,S)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as ex: data=list(ex.map(rank,range(len(ent)),chunksize=8))
    print("FROZEN_RANK min excluded budget",min(data),"all",len(data),flush=True)
    for row in sorted(data)[:12]:print(row)
    raise SystemExit
if '--all' not in sys.argv:
    for i in bl+[e['idx'] for e in summary['upgraded_phases']]:print(sc(i),flush=True)
else:
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as ex: data=list(ex.map(sc, range(len(ent)),chunksize=8))
    fails=sorted([u for u in data if u[4][0][0]>=S*S],key=lambda x:x[4][0],reverse=True)
    print('FULL',len(data),'FAIL',len(fails),'WORST',max(data,key=lambda x:x[4][0]),flush=True)
    for x in fails:print(x)
