#!/usr/bin/env python3
"""Synthetic intersection contraction: finite pure cover relaxation, not a new prime core."""
import json,sys
from pathlib import Path
from collections import Counter
from math import lcm, gcd, prod
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'w32audit'/'out'/'peeling'))
from polynomial_peel import generate,direction,poly

def prime_factors(d, fac):
    if d<1:raise ValueError('nonpositive divisor')
    z={}
    for r in fac:
        while d%r==0:
            z[r]=z.get(r,0)+1;d//=r
    if d!=1:raise ValueError('not a divisor')
    return z

def certificate(q,c,points=0):
    """Return obstruction from upper-cover line counts and point counts."""
    n=sum(c.values())+points
    if q*sum(c.values())+points<q*q:return 'area'
    if points:
        # replace points by arbitrary lines of an already popular direction
        # valid if no cover even after the chosen enlarged superset cover
        cc=c.copy();cc[max(c,key=c.get) if c else 0]+=points;c=cc
    M=max(c.values(),default=0);D=len(c)
    if M<q and n-M<q:return 'direction'
    if D<=q and n<q-1+D:return 'Jamison'
    if M<q and poly(q,c) is not None:return 'poly'
    return None

def main():
    rows=generate(500000,3)
    d=json.load(open(Path(__file__).resolve().parents[3]/'w32audit'/'out'/'peel_scale'/'pilot_500k_i3.json'))
    keep=d['polynomial']['remaining_ps']
    rows={p:rows[p] for p in keep}
    atoms={p:((p,e),) for p,(e,f) in rows.items()}
    original_ids=set(atoms)
    @lru_cache(None)
    def fac(p,d):return prime_factors(d,rows[p][1])
    @lru_cache(None)
    def norm(p,q):return direction(p,rows[p][0],q)
    @lru_cache(None)
    def rowfac(a):
        z={}
        for p,d in a:
            for r,v in fac(p,d).items():z[r]=max(z.get(r,0),v)
        return z
    @lru_cache(None)
    def normal(a,q,M):
        n={norm(p,q) for p,d in a if fac(p,d).get(q,0)==M}
        if not n:raise ValueError('missing normal')
        return next(iter(n)) if len(n)==1 else -1
    step=[];next_id=-1
    while atoms:
        groups={};depth={}
        for i,a in atoms.items():
            for q,v in rowfac(a).items():
                if q not in depth or v>depth[q]:depth[q]=v;groups[q]=[i]
                elif v==depth[q]:groups[q].append(i)
        if not groups:break
        remove=set();why=[]
        for q,ids in groups.items():
            ms=[normal(atoms[i],q,depth[q]) for i in ids]
            c=Counter(m for m in ms if m>=0);points=ms.count(-1)
            obstruction=certificate(q,c,points)
            if obstruction:
                remove.update(ids);why.append([q,depth[q],len(ids),obstruction])
        if remove:
            step.append({'kind':'delete','n_before':len(atoms),'n_delete':len(remove),'layers':why})
            for i in remove:del atoms[i]
            continue
        # full mandatory contraction or partial (only use full below).
        for q,ids in sorted(groups.items(),reverse=True):
            ms=[normal(atoms[i],q,depth[q]) for i in ids]
            if len(ids)>2*q:continue
            c=Counter(m for m in ms if m>=0);points=ms.count(-1)
            all_needed=True
            for m in set(ms):
                c2=c.copy();p2=points
                if m==-1:p2-=1
                else:
                    c2[m]-=1
                    if not c2[m]:del c2[m]
                if not certificate(q,c2,p2):all_needed=False;break
            if not all_needed:continue
            combined=[]
            for i in ids:
                for p,d in atoms[i]:
                    combined.append((p,d//q if fac(p,d).get(q,0)==depth[q] else d))
            combined=tuple(sorted(combined)); old=[list(atoms[i]) for i in ids]
            step.append({'kind':'contract','q':q,'depth':depth[q],'N':len(ids),'new_id':next_id,'new_atoms':combined,'old_atoms':old,'order_lcm':lcm(*(d for p,d in combined))})
            for i in ids:del atoms[i]
            atoms[next_id]=combined;next_id-=1
            break
        else:break
    out={'scope':'finite p<=500k index<=3 pure-cover relaxation from verified polynomial core, synthetic sets not primes','n_initial':len(keep),'n_final_sets':len(atoms),'n_final_genuine':sum(i>0 for i in atoms),'n_final_synthetic':sum(i<0 for i in atoms),'steps':step,'synthetic_sets':{i:a for i,a in atoms.items() if i<0},'remaining_ps':sorted(i for i in atoms if i>0)}
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
