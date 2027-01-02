"""Exact W5/W6 attack on T01 finite exceptional roots, including underdetermined W4."""
import sys,json
from pathlib import Path
from collections import Counter
from independent import *
def one(sh,q,m):
    M2=mat(sh,2,m,q);r,h2=nullvec(M2,q)
    if r!=3:return 'rank2_elsewhere'
    H=[[1,0,x,0,0,0,0] for x in h2]
    M3=mat(sh,3,m,q);act3,A3=slots(sh,3,M3);r,h3=nullvec(A3,q);n=len(act3)
    if r<n-1:return 'higher_m3_nullity'
    hv=[0]*4
    if r==n-1:
        for j,x in zip(act3,h3):hv[j]=x
    M4=mat(sh,4,m,q);act4,A4=slots(sh,4,M4)
    rhs4=rhs(sh,4,m,q,H,M4)
    _,ok,_,_=eliminate(A4,rhs4,q)
    if not ok:return 'w4_inconsistent'
    if sh[0]<4:H[0][4]=add_tail(H,4,sh[0],q)
    M5=mat(sh,5,m,q);_,A5=slots(sh,5,M5)
    M6=mat(sh,6,m,q);act6,A6=slots(sh,6,M6)
    # normalized t=1 phase: h4 variables linear in W6; join with W4 system to allow arbitrary h4 solutions
    rhs0=rhs(sh,6,m,q,H,M6)
    effects=[]
    for j in act4:
        H[j][4]=1;v=rhs(sh,6,m,q,H,M6);H[j][4]=0
        effects.append([(u-x)%q for u,x in zip(rhs0,v)])
    A=[row+[0]*len(act6) for row in A4]+[list(xx)+row for xx,row in zip(zip(*effects),A6)]
    _,can0,_,u=eliminate(A,rhs4+rhs0,q)
    if can0:return 'remaining_s0'
    if r==n:return 'eliminated_v3zero'
    for j,x in enumerate(hv):H[j][3]=x
    _,can5,_,_=eliminate(A5,rhs(sh,5,m,q,H,M5),q)
    if not can5:return 'eliminated_w5_s0'
    _,_,_,v=eliminate(A,rhs4+rhs(sh,6,m,q,H,M6),q)
    vv=[(y-x)%q for x,y in zip(u,v)];j=next((i for i,x in enumerate(vv) if x),None)
    if j is None:return 'eliminated_w6'
    ratio=-u[j]*pow(vv[j],-1,q)%q
    # for t !=0, s²=ratio*t³ has a solution over Fq iff ratio nonzero (take t=ratio,s=ratio²)
    if ratio and all((a+ratio*b)%q==0 for a,b in zip(u,vv)):return 'remaining_curve'
    return 'eliminated_w6'
p=json.load(open(sys.argv[1]));out=[];seen=set()
for e in p['consistent_exceptions']:
    sh,q,m=tuple(e['shape']),int(e['q']),int(e['m0'])
    if (sh,q,m) in seen:continue
    seen.add((sh,q,m))
    v=one(sh,q,m);out.append({'shape':sh,'q':str(q),'m':str(m),'q_gt307':q>307,'result':v})
print(json.dumps({'counts':dict(Counter(x['result'] for x in out)),'large_counts':dict(Counter(x['result'] for x in out if x['q_gt307'])),'records':out},indent=2))
