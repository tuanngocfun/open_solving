from pathlib import Path
P=Path(__file__).resolve().parents[3]/'w29audit/out/joint57/verify_q57.py'
ctx=dict(__file__=str(P))
exec(compile(P.read_text().split("table=J['part3_tightened_lp_sweep']['table'];")[0],str(P),'exec'),ctx)
globals().update({k:v for k,v in ctx.items() if k!='__file__' and not k.startswith('__')})
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json

# Parallel neither gives guaranteed intersection; a pair of normals transverse
# modulo r gives an invertible map modulo all powers, so intersection mass 1/(m*M).
def transverse(g,h,r,ix):
    m,u,v=g[ix]; M,U,V=h[ix]
    return (u*V-v*U)%r!=0

def residual_bound(g,r,ix,nsh,ndp,sh,dp):
    ts=F(1,r) if nsh>sum(not transverse(g,h,r,ix) for h in sh) else F(0)
    td=F(1,r*r) if ndp>sum(not transverse(g,h,r,ix) for h in dp) else F(0)
    return max(ts,td)

# Cross-depth Hunter: same proof, but distinct individual line densities,
# not n*constant. Build worst all-offset bound for each occupancy pair.
def joint_hunter(gs,r,ix):
    mass=sum((F(1,g[ix][0]) for g in gs),F(0))
    parent=list(range(len(gs)))
    def find(a):
        while a!=parent[a]:a=parent[a]
        return a
    es=[(lb(g[ix],h[ix],r),a,b) for a,g in enumerate(gs) for b,h in enumerate(gs) if a<b]
    for wt,a,b in sorted(es,reverse=True):
        ra,rb=find(a),find(b)
        if ra!=rb:parent[rb]=ra;mass-=wt
    return min(F(1),mass)
joint5={(a,d):max(joint_hunter(g+h,5,9) for g in combinations(grps[0],a) for h in combinations(grps[3],d)) for a in range(7) for d in range(4)}
joint7={(b,e):max(joint_hunter(g+h,7,10) for g in combinations(grps[1],b) for h in combinations(grps[4],e)) for b in range(9) for e in range(4)}
tight=[]
for a,b,c,d,e in st:
    a5=min(F(1),ht[0][a]+ht[3][d],joint5[a,d]);a7=min(F(1),ht[1][b]+ht[4][e],joint7[b,e])
    mixed=[]
    for g in grps[2]:
        l5=residual_bound(g,5,9,a,d,grps[0],grps[3]);l7=residual_bound(g,7,10,b,e,grps[1],grps[4])
        mixed.append(F(1,35)*(1-l5)*(1-l7))
    mixed_cap=min(ht[2][c],sum(sorted(mixed,reverse=True)[:c]))
    tight.append(min(F(1),1-(1-a5)*(1-a7)+mixed_cap))

import subprocess
def direction(g,q,ix):
 m,u,v=g[ix]
 if u%q:return (v*pow(u,-1,q))%q
 return q
def profiles(q,sh,ix):
 inp=f"{q} {len(sh)} "+" ".join(str(direction(g,q,ix)) for g in sh)
 o=subprocess.check_output([str(Path(__file__).with_name("profiles"))],input=inp,text=True).splitlines()
 z={};i=0
 while i<len(o):
  k,n=map(int,o[i].split());i+=1
  z[k]=[tuple(map(int,l.split())) for l in o[i:i+n]];i+=n
 return z
p5=profiles(5,grps[0],9);p7=profiles(7,grps[1],10)
print("profiles5",[len(v) for v in p5.values()],"profiles7",[len(v) for v in p7.values()],flush=True)
# Given actual shallow union, use upper count residual for each deep line.
# Express pure union caps in units q^3 (shallow cells q per coarse point; deep leftover fraction R / q^3).
# Mixed rectangle residual upper bound uses profile maximum remaining points per direction.
def profile_caps(q,pr,sh,dp,mixed,ix,joint):
 out={}
 for k,ps in pr.items():
  for d in range(len(dp)+1):
   caps=set()
   for u,*m in ps:
    raw=u*q+sum(sorted((m[direction(g,q,ix)] for g in dp),reverse=True)[:d])
    pure=min(F(1),F(raw,q**3),joint[k,d])
    rr=tuple(min(F(m[direction(g,q,ix)],q),1-residual_bound(g,q,ix,k,d,sh,dp)) for g in mixed)
    caps.add((pure,*rr))
   # preserve only componentwise maximal profiles
   out[k,d]=[a for a in caps if not any(a!=b and all(x<=y for x,y in zip(a,b)) for b in caps)]
 return out
A=profile_caps(5,p5,grps[0],grps[3],grps[2],9,joint5)
B7=profile_caps(7,p7,grps[1],grps[4],grps[2],10,joint7)
print("profile caps5",sum(map(len,A.values())),"7",sum(map(len,B7.values())),flush=True)
old_tight=tight
# Common denominator 35^4: pure denominator q^4, residual denominator q^2.
def intprofile(p,q):
 u=p[0]*q**4
 rr=[x*q*q for x in p[1:]]
 need(u.denominator==1 and all(x.denominator==1 for x in rr),"integer scale")
 return (int(u),*(int(x) for x in rr))
Ai={k:[intprofile(p,5) for p in ps] for k,ps in A.items()}
Bi={k:[intprofile(p,7) for p in ps] for k,ps in B7.items()}
den=35**4
h=[int(x*den) for x in ht[2]]
Qcap={}
for (a,d),ps in Ai.items():
 for (b,e),ts in Bi.items():
  best=[0]*8
  for pa in ps:
   for pb in ts:
    base=pa[0]*7**4+pb[0]*5**4-pa[0]*pb[0]
    if base>=den:
     best=[den]*8;break
    z=sorted((pa[i]*pb[i]*35 for i in range(1,8)),reverse=True)
    sm=0
    best[0]=max(best[0],base)
    for c,v in enumerate(z,1):
     sm+=v
     best[c]=max(best[c],min(den,base+min(h[c],sm)))
   if best[0]==den:break
  Qcap[a,b,d,e]=best
tight=[min(F(Qcap[a,b,d,e][c],den),old_tight[i]) for i,(a,b,c,d,e) in enumerate(st)]
print("W33 improvements",sum(x<y for x,y in zip(tight,old_tight)),"max",max(y-x for x,y in zip(tight,old_tight)),flush=True)
need(all(x<=y for x,y in zip(tight,alpha)),'not a refinement')
print('exact refinement improves',sum(x<y for x,y in zip(tight,alpha)),'of',len(st),'states; max gap',max(y-x for x,y in zip(tight,alpha)),flush=True)
# no deduction claimed; optional new dual solve.
out=dict(scope='conditional inherited Model B q5/7 block',states=len(st),improved=sum(x<y for x,y in zip(tight,alpha)),max_gap=str(max(y-x for x,y in zip(tight,alpha))),old=[str(x) for x in alpha],new=[str(x) for x in tight])
Path(__file__).with_name('refinement_fast.json').write_text(json.dumps(out,indent=2))
if '--solve' in sys.argv:
 import numpy as np
 from scipy.optimize import linprog
 B=[ETA]+eqB+list(map(F,K['b_ub_exact']))+[ETA*x for x in cb];E=7
 specs=[(x,1) for x in eq]+K['ub_specs'];V=len(B)
 d=F(3,20); G=[max(F(0),(a-d)/(1-d))/ETA for a in tight]+[F(0)]*len(st)
 rows_live=[];rows_dead=[]
 for u in st:
    un=[sgn*occupancy_term(u,s) for s,sgn in specs]
    cn=[occupancy_term(u,s) for s in cs]
    rows_live.append([1]+un+cn);rows_dead.append([0]+un+[0]*len(cs))
 rows=rows_live+rows_dead; A=np.array(rows,dtype=np.float64);gf=np.array([float(g) for g in G]);bf=np.array([float(b) for b in B])
 active=set(np.linspace(0,len(rows)-1,300,dtype=int)); active|={i for i in range(len(rows)) if sum(st[i%len(st)])<=2}
 for it in range(120):
    ids=sorted(active)
    sol=linprog(bf,A_ub=-A[ids],b_ub=-gf[ids],bounds=[(None,None)]*E+[(0,None)]*(V-E),method='highs-ds')
    need(sol.success,sol.message)
    slacks=A@sol.x-gf
    if slacks.min()>=-1e-9:break
    bad=np.where(slacks<-1e-9)[0];active.update(map(int,bad[np.argsort(slacks[bad])[:100]]))
 else:raise RuntimeError('cutting plane budget')
 SCALE=10**12
 y=[F(round(float(v)*SCALE),SCALE) if i<E else F(max(0,round(float(v)*SCALE)),SCALE) for i,v in enumerate(sol.x)]
 vals=[sum(F(a)*v for a,v in zip(rr,y) if a and v) for rr in rows]
 shift=max(F(0),max(g-v for g,v in zip(G,vals))); y[1]+=shift
 need(all(v>=0 for v in y[E:]),'negative multiplier')
 minslack=min(sum(F(a)*v for a,v in zip(rr,y) if a and v)-g for rr,g in zip(rows,G));need(minslack>=0,'infeasible exact')
 raw=sum(a*b for a,b in zip(y,B));total=min(F(1),raw+extra/(1-d));old=F(json.load(open(Path(__file__).resolve().parents[3]/'w32audit/out/q57_frontier/dual.json'))['total_exact'])
 res={'scope':'same inherited q5/7 block and moment law','delta':str(d),'dual_exact':[str(x) for x in y],'dual_obj_exact':str(raw),'min_slack_exact':str(minslack),'verified_columns':len(rows),'total_exact':str(total),'prior_total':str(old),'gain_exact':str(old-total),'total_ceil24':-(-total.numerator*10**24//total.denominator),'gain_floor24':(old-total).numerator*10**24//(old-total).denominator}
 Path(__file__).with_name('dual_fast.json').write_text(json.dumps(res,indent=2)+'\n')
 print('new total ceil24',res['total_ceil24'],'gain floor24',res['gain_floor24'],'verified',res['verified_columns'],flush=True)
