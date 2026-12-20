"""Exact full-grid replay of Wave-4 cube 6,718; uses the audited Wave-3 125k census."""
import sys, ast, json
from pathlib import Path
from fractions import Fraction as F
from math import lcm
from functools import lru_cache
from itertools import product, accumulate
from collections import Counter
import numpy as np
P=Path(__file__).resolve().parent.parent
Z=P/'w3input/erdos203_wave3_release'
sys.path[:0]=[str(P/'mod3_release/publish/replay/mod144'),str(P/'wave2_audit')]
# The pinned source verifies the exact 730-row hash and every row's order.
# Reuse this known table rather than refactoring the same archived integers.
import types
fp=P/'mod3_release/publish/replay/mod144/frontier_base.py'
src=fp.read_text(); token='known_extra=dict(more(EEXT))'
assert src.count(token)==1
table=json.loads((Z/'certificates/cert_cube_5091.json').read_text())['real_rows']
module=types.ModuleType('frontier_base'); module.__file__=str(fp)
module.__dict__['_rows730']={int(r['p']):r['e'] for r in table if 35000<r['e']<=40000}
sys.modules[module.__name__]=module
exec(compile(src.replace(token,'known_extra=_rows730'),str(fp),'exec'),module.__dict__)
import frontier_base as f
from tail144 import exact_tail
from split_linear import max_split
D=P/'w4input/erdos203_wave4_master_release'
data=json.loads((D/'manifests/cube_m12_125k_manifest.json').read_text())
assert data['branch']=='cube' and data['modulus']==12 and data['E_target']==125000
assert data['LB']==6718 and data['keep5'] is False
extra=tuple(sorted(map(tuple,json.loads((Z/'census/extra_allgroups_125k.json').read_text()))))
assert len({p for p,e in extra})==len(extra)==4951
old=exact_tail(f.fl,40000)[0]; fresh=exact_tail(f.fl,125000)[0]
T={k:min(F(9,10)*v,fresh[k]) for k,v in old.items()}
NPS=10**9
assert data['S']==NPS
rows=[]
for p,e,b,t,c,lock in f.finite_profiles(extra):
    raw=f.profile(p,e)
    rows.append((b,raw,c*F(raw[0],t[0]),lock))
assert len(rows)==data['R0_count']==8383
synthetic=[(j,t,g*c,False) for (j,g),c in T.items() for t in f.primitive_type(g)]
assert len(f.tails_for(T))==data['tail5_count']==526
A=[(4,1,3),(6,2,1),(12,1,4),(18,1,13),(16,14,1)]
ALL=list(product(range(144),repeat=2))
def hit(x,y):
    return tuple((a*x+b*y)%g for g,a,b in A)
H={hit(x,y) for x,y in ALL if x%3==0 and y%3==0}
period=tuple(g for g,a,b in A)
reps=set(product([0],[0,3],[0,3,6,9],[0,9],[0]))
legal=list(product(*(range(0,g,3 if g%3==0 else 1) for g in period)))
phase={}
assert len(reps)==16 and len(H)==192 and len(legal)==3072
def brute(Pref,N):
    u,v,w=[np.asarray(s[:N+1],dtype=np.int64) for s in Pref]
    assert (NPS+int(w[-1]))*NPS < 2**63
    u=np.minimum(u,NPS); v=np.minimum(v,NPS)
    z=(-1,())
    for j in range(N+1):
        r=N-j; b=v[j]
        s=b*NPS+(NPS-b)*u[:r+1]+NPS*w[r::-1]
        q=int(s.max()); i=int(np.flatnonzero(s==q)[-1])
        z=max(z,(q,(i,j,r-i)))
    return z
for m in (12,):
    raw_weights=data['orbits']; weights={ast.literal_eval(r):law for r,law in raw_weights.items()}
    assert len(weights)==len(raw_weights)==16
    assert set(weights)==reps
    n=data['LB']-1
    witness={}
    binding_only='--binding-only' in sys.argv
    binding=(0,3,3,9,0)
    for rep,entry in sorted(weights.items()):
        if binding_only and rep!=binding:continue
        assert tuple(entry['rep'])==rep
        pts=[(x,y) for x,y in ALL if (x%3 or y%3) and all(a!=b for a,b in zip(hit(x,y),rep))]
        Ls=[(x%m)*m+y%m for x,y in pts]
        counts=Counter(Ls)
        labels,totals,ws=(entry[k] for k in ('slice_labels','slice_base_totals','slice_mass_integers'))
        assert len(labels)==len(totals)==len(ws)==entry['dim']==len(counts)
        assert all(type(s)==int for s in labels) and all(type(c)==int and c>0 for c in totals)
        W=dict(zip(labels,ws))
        assert set(W)==set(counts) and all(type(w)==int and w>=0 for w in W.values())
        assert {s:12*c for s,c in zip(labels,totals)}==counts
        assert sum(W.values())==entry['normalizer_sum']>0
        d=lcm(*counts.values())
        v={s:W[s]*(d//c) for s,c in counts.items()}
        w=[v[s] for s in Ls]; total=d*sum(W.values())
        assert sum(w)==total
        use_i64=total<=2**63-1
        x,y=np.array(pts,dtype=np.int64).T
        @lru_cache(None)
        def peak(p,locked):
            g,a,b=p
            ix=(a*x+b*y)%g
            if use_i64:
                h=np.zeros(g,dtype=np.int64)
                np.add.at(h,ix,np.array(w,dtype=np.int64))
            else:
                h=[0]*g
                for i,ww in zip(ix,w):h[int(i)]+=ww
            return int(max(h[::3] if locked and g%3==0 else h))
        def tick(p,c,locked):
            return -(-(NPS*c.numerator*peak(p,locked))//(total*c.denominator))
        RR=[[],[],[]]
        for b,t,c,locked in rows:RR[b].append(tick(t,c,locked))
        tail=[0,0,0]
        for b,t,c,locked in synthetic:tail[b]=max(tail[b],tick(t,c,locked))
        assert tail==entry['far'], (rep,tail,entry['far'])
        lo,hi=entry['rank_lo'],entry['rank_hi']
        assert type(lo)==type(hi)==int and 0<lo<hi<=15000 and hi==lo+1
        pref=[list(accumulate(sorted(R+[far]*hi,reverse=True)[:hi],initial=0)) for R,far in zip(RR,tail)]
        low,high=max_split(pref,lo,NPS),max_split(pref,hi,NPS)
        assert list((low[0],list(low[1])))==entry['at_lo']
        assert list((high[0],list(high[1])))==entry['at_hi']
        assert low[0]<NPS**2<=high[0]
        witness[rep]=lo
        print('phase',rep,'rank',lo,'tail',tail,'pass',low,'next',high,flush=True)
        if rep==binding:
            assert (lo,hi)==(6712,6713)
            assert low==brute(pref,lo) and high==brute(pref,hi)
            assert low==(999981902619364770,(26,275,6411))
            assert high==(1000014129619364770,(26,275,6412))
            print('brute split binding parity',lo,low,hi,high,flush=True)
            if binding_only:sys.exit(0)
    preimages={}
    for rep in sorted(reps):
        for h in H:
            z=tuple((a+b)%g for a,b,g in zip(rep,h,period))
            assert z not in preimages
            preimages[z]=rep
    assert set(preimages)==set(legal)
    overall=10**9
    for mask in range(32):
        ids=[i for i in range(5) if mask>>i&1]
        best={}
        for full,rep in preimages.items():
            key=tuple(full[i] for i in ids)
            v=witness[rep]+len(ids)
            best[key]=max(best.get(key,0),v)
        floor,key=min((v,k) for k,v in best.items())
        overall=min(overall,floor)
        print('mask',mask,'partial',len(best),'excluded',floor,'key',key,flush=True)
    assert overall==n==6717
    print('PASS 125k mod-12 excluded budget',overall,'lower bound',overall+1,flush=True)
print('Full-grid arithmetic with previously audited Wave-3 125k census and Wave-4 frozen laws.')
