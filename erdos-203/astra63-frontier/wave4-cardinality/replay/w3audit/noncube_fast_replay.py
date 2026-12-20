"""Independent exact bin batching for strict score/phase verification."""
from pathlib import Path
import hashlib
import json
import math
import runpy
import sys
import types
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
src=ROOT/'w3input/erdos203_wave3_release'
archived=ROOT/'mod3_release/publish/replay/mod144'
original=archived/'frontier_base.py'
cert=json.loads((src/'certificates/cert_cube_5091.json').read_text())
rows=sorted((int(r['p']),r['e']) for r in cert['real_rows'] if 35000<r['e']<=40000)
assert len(rows)==730 and hashlib.sha256(''.join(f'{p} {e}\n' for p,e in rows).encode()).hexdigest()=='a98e845db719365c3ccbb62bfffd5b1f8b298ccfb8b0b5e7c69206ad8f8dbe55'
# Load verified finite archive snapshot in place of expensive reconstruction.
f=types.ModuleType('frontier_base')
f.__file__=str(original)
sys.path.insert(0,str(archived))
sys.modules[f.__name__]=f
code=original.read_text()
needle='known_extra=dict(more(EEXT))'
assert code.count(needle)==1
exec(compile(code.replace(needle,f'known_extra={dict(rows)!r}'),str(original),'exec'),f.__dict__)
vr=runpy.run_path(str(src/'verifiers/verify_noncube_manifest.py'))
from noncube_lift import lifted,prior

def hitfast(W,mass,ent,forms):
    # Producer stores total K0-fiber mass at x=0..35 only.
    # Raw full-grid verification of worst cases is separate.
    assert not np.any(W[36:])
    X,Y=np.where(W[:36]>0)
    values=W[X,Y]
    assert int(values.sum())==mass and 0<mass<2**63
    if 'slice_mass_integers' in ent:
        m=ent['slice_modulus']; raw=ent['slice_mass_integers']
        assert 12%m==0 and all(type(v) is int and v>=0 for v in raw)
        norm=ent['normalizer_sum']
        assert norm==sum(raw)>0
        labels=[tuple(z) for z in ent['slice_labels']]
        order={tuple(z):i for i,z in enumerate(labels)}
        assert len(order)==len(raw)==len(labels)
        sid=np.array([order[int(x%m),int(y%m)] for x,y in zip(X,Y)])
        Z=np.zeros(len(labels),np.int64); np.add.at(Z,sid,values)
        totals=list(map(int,Z))
        assert totals==ent['slice_base_totals'] and min(totals)>0
        L=math.lcm(*totals); denom=L*norm
        scales=[L//z*w for z,w in zip(totals,raw)]
    else:
        sid=np.zeros(X.size,np.int64); scales=[1]; denom=mass
    out={}
    for h,a,b in forms:
        assert (36*a+72*b)%h==0
        tags=(a*X+b*Y)%h+h*sid
        B=np.zeros(len(scales)*h,np.int64); np.add.at(B,tags,values)
        B=B.reshape(len(scales),h).tolist()
        out[h,a,b]=max(sum(v*scale for v,scale in zip(col,scales)) for col in zip(*B))
    return out,denom

if __name__=='__main__':
    d=json.loads((src/'manifests/noncube_m12_global_manifest.json').read_text())
    N,S=d['N_slice'],d['S']
    rr,tt,_=vr['load_slice_rows'](src/'census/census_mixed100k.json',f)
    forms={u for group in rr+tt for u,_ in group}
    keys={(tuple(v['rep']),v['t37']) for v in d['entries']}
    assert keys=={(rep,t) for rep in f.orbit_reps(False) for t in range(12)}
    assert len(keys)==len(d['entries'])==576
    bank=prior()
    worst=(-1,())
    for idx,e in enumerate(d['entries'],1):
        key=(tuple(e['rep']),e['t37'])
        W,mass=vr['build_grid_144'](*key,bank,f,lifted)
        hits,denom=hitfast(W,mass,e,forms)
        _,prefix=vr['build_group_weights_and_prefixes'](rr,tt,hits,denom,N,S)
        ans=vr['max_split_linear'](prefix,N,S)
        assert ans==(e['charge_num'],tuple(e['split'])) and ans[0]<S*S,(key,ans,e['charge_num'],e['split'])
        worst=max(worst,(ans[0],key))
        if idx%96==0: print(idx,worst,flush=True)
    print('All 576/576 exact scores and splits matched',worst,flush=True)
