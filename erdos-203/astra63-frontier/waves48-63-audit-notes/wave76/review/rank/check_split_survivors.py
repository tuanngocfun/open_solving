#!/usr/bin/env python3
"""Split/distinct-root and direct cover check of all surviving projective rays from fully ranked extra M2 cases."""
from pathlib import Path
import ast,re,sys,runpy
from collections import Counter
def need(c,m):
    if not c:raise ValueError(m)
w=runpy.run_path(sys.argv[2]);calc,extend,solve,get_M=(w[x] for x in ('calc','extend','solve','get_M'))
cnt=Counter()
for line in Path(sys.argv[1]).read_text().splitlines():
    if 'HOLD surviving' not in line:continue
    mo=re.match(r'(\([^)]*\)) (\d+) (\d+) NULLS .* HOLD surviving (\[.*\])',line)
    need(mo is not None,'parse')
    t,q,m0,rays=ast.literal_eval(mo[1]),int(mo[2]),int(mo[3]),ast.literal_eval(mo[4])
    mats={w:get_M(t,m0,q,w) for w in range(2,max(t)+1)}
    bs2=solve(mats[2][0],[0]*len(mats[2][0]),q)[1];split=0;examples=[]
    for u,v in rays:
        for l in range(1,q):
            E=[[1,0] for _ in t];vec=[0]*4
            for i,e,f in zip(mats[2][1],bs2[0],bs2[1]):vec[i]=l*(u*e+v*f)%q
            E=extend(E,2,vec,t)
            for k in range(3,max(t)+1):
                M,act=mats[k];rr=calc(t,m0,q,k,E)
                pp,bb=solve(M,[(-j)%q for j in rr],q)
                need(pp is not None and not bb,('bad survivor',t,q,m0,u,v,l,k))
                vec=[0]*4
                for i,j in zip(act,pp):vec[i]=j
                E=extend(E,k,vec,t)
            sets=[]
            for poly,n in zip(E,t):
                rr=[]
                for x in range(q):
                    val=0
                    for coef in poly: val=(val*x+coef)%q
                    if val==0:rr.append(x)
                if len(rr)!=n:break
                sets.append(rr)
            if len(sets)<4:continue
            A,B,C,D=sets
            need(all(((a+b)%q in C or (a+m0*b)%q in D) for a in A for b in B),('not actual cover',t,q,m0,sets))
            split+=1
            if not examples:examples.append(sets)
    cnt['keys']+=1;cnt['covers']+=split
    if split:cnt['live']+=1
    else:cnt['excluded']+=1
    print(t,q,m0,'rays',len(rays),'scales_checked',len(rays)*(q-1),'distinct_split_covers',split,'example',examples,flush=True)
print('SUMMARY',cnt)
