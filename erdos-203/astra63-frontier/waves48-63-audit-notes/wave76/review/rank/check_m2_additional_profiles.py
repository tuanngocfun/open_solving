#!/usr/bin/env python3
"""Profile additional genuine M2 rank-drop candidates; only scoped nullity 2 and full higher rank elimination."""
import ast,sys,runpy
from pathlib import Path
from collections import Counter
def need(c,msg):
    if not c:raise ValueError(msg)
p=Path(sys.argv[1]);cases=ast.literal_eval(next(x[len("ALL_EXTRA "):] for x in p.read_text().splitlines() if x.startswith("ALL_EXTRA ")))
w=runpy.run_path(sys.argv[2]);calc,extend,solve,get_M=(w[x] for x in ('calc','extend','solve','get_M'))
m=runpy.run_path(sys.argv[3]);root=m['solve_homogeneous_quadratic_projective']
C=Counter()
for t,q,z0 in cases:
    need(max(t)<q and z0 not in (0,1,q-1),('proper',t,q,z0))
    need(not any(calc(t,z0,q,0,[[1]]*4)),('K0',t,q,z0))
    M1,act=get_M(t,z0,q,1);need(solve([[r[2],r[3]] for r in M1],[0]*len(M1),q)==([0,0],[]),('centering',t,q,z0))
    mats={w:get_M(t,z0,q,w) for w in range(2,max(t)+1)}
    bs={w:solve(M,[0]*len(M),q)[1] for w,(M,act) in mats.items()}
    dims=tuple(len(bs[w]) for w in sorted(bs))
    if dims[0]!=2 or any(dims[1:]):
        C['other']+=1
        print(t,q,z0,'NULLS',dims,'HOLD higher/other ranks',flush=True);continue
    def st2(z,y):
        E=[[1,0] for _ in t];v=[0]*4
        for i,e,f in zip(mats[2][1],bs[2][0],bs[2][1]):v[i]=(z*e+y*f)%q
        return extend(E,2,v,t)
    def step(E,w):
        M,act=mats[w]; rr=calc(t,z0,q,w,E)
        part,basis=solve(M,[(-z)%q for z in rr],q)
        if part is None:return None
        need(not basis,'multiple higher weights')
        v=[0]*4
        for i,z in zip(act,part):v[i]=z
        E=extend(E,w,v,t)
        need(not any(calc(t,z0,q,w,E)),'residue nonzero')
        return E
    M4=mats[4][0];left=solve(list(zip(*M4)),[0]*len(M4[0]),q)[1]
    r4=[calc(t,z0,q,4,step(st2(a,b),3)) for a,b in ((1,0),(0,1),(1,1))]
    c=[]
    for v in left:
        A,D,E=[sum(i*j for i,j in zip(v,r))%q for r in r4];B=(E-A-D)%q
        if A or B or D:c.append((A,B,D))
    if c:
        rr=[(z,y) for z,y in root(*c[0],q) if all((A*z*z+B*z*y+D*y*y)%q==0 for A,B,D in c)]
    else:
        # Finite exact enumeration only if affordable.
        if q>1000:C['other']+=1;print(t,q,z0,'no projective restriction','HOLD');continue
        rr=[(z,1) for z in range(q)]+[(1,0)]
    survivors=[];fws=[]
    for z,y in rr:
        E=st2(z,y)
        for w in range(3,max(t)+1):
            E=step(E,w)
            if E is None:fws.append(w);break
        else:
            survivors.append((z,y))
    if not survivors:
        C['eliminated']+=1
        print(t,q,z0,'NULLS',dims,'ELIMINATED roots',len(rr),'fail weights',Counter(fws),flush=True)
    else:
        C['other']+=1
        print(t,q,z0,'NULLS',dims,'HOLD surviving',survivors,flush=True)
print('SUMMARY',C)
