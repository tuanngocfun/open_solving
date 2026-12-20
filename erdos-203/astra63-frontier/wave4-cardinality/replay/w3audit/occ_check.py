import argparse, json, sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import gcd, lcm
from functools import lru_cache
import numpy as np
root=Path(__file__).resolve().parents[1]
rel=root/'w3input/erdos203_wave3_release'
sys.path.insert(0,str(root/'mod3_release/publish/replay/mod144'))
S=10**9

parser=argparse.ArgumentParser()
parser.add_argument('--all',action='store_true')
parser.add_argument('--workers',type=int,default=1)
parser.add_argument('--scores',action='store_true')
parser.add_argument('--finite-tail',action='store_true')
parser.add_argument('--extension-pilot',action='store_true')
parser.add_argument('--repair-pilot',action='store_true')
parser.add_argument('--repair12',action='store_true')
args=parser.parse_args()
def load(x):return json.loads((rel/x).read_text())
o=load('manifests/noncube_m4_occ_manifest.json')
base=load('manifests/noncube_m4_2025_manifest.json')
cases=o['cases']
total=o['N_tot'];K=o['k_star']
af=((4,1,3),(6,2,1),(12,1,4),(18,1,13),(16,14,1))
H={tuple((a*x+b*y)%n for n,a,b in af) for x in range(144) for y in range(144)}
R=list(product((0,),(0,3),range(12),(0,9),(0,)))
assert len({tuple((u+v)%n for u,v,(n,a,b) in zip(r,h,af)) for h in H for r in R})==48*len(H)==4*6*12*18*16
ker=[(x,y) for x in range(144) for y in range(144) if all((a*x+b*y)%n==0 for n,a,b in af)]
assert len(ker)==12 and {(x+26*y)%36 for x,y in ker}=={0,12,24}
want={(r,t,k) for r in R for t in range(12) for k in range(K)}
assert len(cases)==len(want)==19584 and {(tuple(r),t,k) for r,t,k,*_ in cases}==want
e0={(tuple(e['rep']),e['t37']):e for e in base['entries']}
assert set(e0)=={(r,t) for r,t,_ in want} and len(base['entries'])==576
laws={d['law_ref']:d for d in o['fresh_lp_laws']}
assert len(laws)==len(o['fresh_lp_laws'])==3
mode=Counter()
for r,t,k,z,s,m,l in cases:
 r=tuple(r);mode[m]+=1
 assert all(type(v) is int and v>=0 for v in s) and sum(s)==total-k and 0<=z<S*S
 if m=='uniform_base':assert l==m
 elif m=='m4_saved':assert l==m and e0[r,t]['mode']=='m4_reweight'
 else:
  assert m=='m4_fresh_lp'
  d=laws[l];assert (tuple(d['rep']),d['t37'])==(r,t) and d['solved_for_k']<=k
  if d['solved_for_k']==k:assert (d['charge_num_at_solved_k'],d['split_at_solved_k'])==(z,s)
assert total==base['N_slice']+K==2059 and o['global_lower_bound']==total+1==2060
assert mode=={k:v for k,v in o['mode_counts'].items() if v}
worst=max(cases,key=lambda x:x[3]);assert worst[3]==o['worst_case']['charge_num']
print('MANIFEST membership/debits/modes PASS',dict(mode),'worst',worst,flush=True)
T=load('census/odd_tails_mixed100k_M50_Q97_H600000.json')
C=load('census/census_mixed100k.json')
assert len({(b,g) for b,g,x in T})==len(T)==22
for b,g,x in T:
 assert len(x)==50
 for n,d in x:
  val=F(n,d)
  assert (g*600001**6*val**7>=1 if b else 600001*val>=1)
print('INFINITE tail numeric gates 1100/1100 PASS; finite tail envelope validity separate',flush=True)
if not (args.scores or args.finite_tail or args.extension_pilot or args.repair_pilot or args.repair12):sys.exit(0)
from types import ModuleType
fp=root/'mod3_release/publish/replay/mod144/frontier_base.py'
code=fp.read_text();needle='known_extra=dict(more(EEXT))'
assert code.count(needle)==1
f=ModuleType('frontier_base')
f.__file__=str(fp);sys.modules[f.__name__]=f
f._old730={int(r['p']):r['e'] for r in load('certificates/cert_cube_5091.json')['real_rows'] if 35000<r['e']<=40000}
exec(compile(code.replace(needle,'known_extra=_old730'),str(fp),'exec'),f.__dict__)
from noncube_lift import lifted,prior
from verify144 import max_splits
assert R==f.orbit_reps(False)
# Establish the local coefficient hypotheses used by the numerical seventh-power test.
assert F(25,24)**7<=5
assert all(c**7<=q for q,c in f.fl.items())
for q,aa in f.anchors.items():
 if q>97 or len(aa)<2:continue
 local=[F(q*q,q*q-1),F(q,q-1)]+[F(q*(q-1),(q-1)*(q-j+1)-1) for j in range(2,len(aa))]
 assert max(local)<=f.fl[q]
print('LOCAL inflation inequalities PASS (fixed, variable, puncture fallback)',flush=True)


@lru_cache(None)
def occ(small,M):
 ret=[F(1)]*M
 for q in small:
  kq=len(f.anchors[q]); vals=[F(q*q,q*q-1),F(q,q-1)]+[F(q*(q-1),(q-1)*(q-j+1)-1) if j<kq else f.fl[q] for j in range(2,min(kq,M-1)+1)]
  ret=[max(ret[k-j]*c for j,c in enumerate(vals[:k+1])) for k in range(M)]
 return tuple(ret)

def pricing(e,parts):
 b=F(1,e);small=[]
 for q in parts:
  if q in f.anchors and len(f.anchors[q])>=2 and q<=97:small.append(q)
  elif q>=5:b*=f.fl.get(q,F(q*q,q*q-1))
 return b,tuple(small)

if args.finite_tail:
 from math import isqrt
 H=600000; excluded={e for e,*_ in C['orders']};spf=list(range(H+1))
 for q in range(2,isqrt(H)+1):
  if spf[q]==q:
   for e in range(q*q,H+1,q):
    if spf[e]==e:spf[e]=q
 def parts(v):
  out=[]
  while v>1:
   q=spf[v];out.append(q)
   while v%q==0:v//=q
  return out
 tails0={tuple(x[:2]):[F(*s) for s in x[2]] for x in T}
 bounds={};n=0
 for e in range(40001,H+1):
  if e in excluded:continue
  ff=parts(e);g=gcd(e,144);b=0 if ff[-1]<=3 else (1 if g==1 else 2)
  v,small=pricing(e,ff)
  key=(b,g,small);bounds[key]=max(bounds.get(key,0),v);n+=1
 for (b,g,small),v in bounds.items():
  assert all(v*c<=t for c,t in zip(occ(small,50),tails0[b,g])),(b,g,small,v)
 print('FINITE tail supplied-exclusion envelope PASS',n,len(bounds),'all 50 slots per key',flush=True)
 if not (args.scores or args.extension_pilot or args.repair_pilot or args.repair12):sys.exit(0)

def cof(e,parts):
 b,small=pricing(e,parts)
 return tuple(b*x for x in occ(small,K))
def r0(t):
 g,a,b=t;h=gcd(g,36*(a+2*b));return h,a%h,b%h
rows=[]
extra=tuple(map(tuple,C['extra']))
for p,e,g,t,c,_ in f.finite_profiles(extra):
 if p==37:continue
 u=r0(f.profile(p,e));v=tuple(u[0]*s for s in cof(e,tuple(f.fac(e))))
 for q in f.fac(e):
  if len(f.anchors.get(q,[]))==1:
   a=f.anchors[q][0]
   if f.norm(p,e,q)!=f.norm(a,f.rows[a],q):v=tuple(s/f.fl[q] for s in v)
 rows.append((g,u,v))
tails=[(b,u,tuple(u[0]*F(n,d) for n,d in x[:K])) for b,g,x in T for u in set(map(r0,f.primitive_type(g)))]
forms={u for b,u,c in rows+tails}
bank=prior()
@lru_cache(2)
def geometry(rep):
 w=np.array(lifted(bank,rep),dtype=np.int64)
 x,y=np.array([((x+12*z)%144,(y+24*z)%144) for x,y in f.safe_cells(False,rep) for z in range(3)],dtype=np.int64).T
 tags={u:(u[1]*x+u[2]*y)%u[0] for u in forms}
 return w,x,y,tags

@lru_cache(8)
def peak(rep,t,m,l):
 w,x,y,tags=geometry(rep)
 stop=((x+26*y)%36==t).reshape(-1,3)
 r=stop.sum(axis=1)
 base=(np.where(r==0,2,3)[:,None]*(~stop)*w[:,None]).ravel()
 layer=[]
 if m=='uniform_base':
  div=sum(map(int,base))
  layer=[(np.ones(len(base),dtype=bool),1)]
 else:
  d=e0[rep,t] if m=='m4_saved' else (e12[rep,t] if m=='m12_saved' else laws[l])
  q=d['slice_modulus']
  ids=list(map(tuple,d['slice_labels']))
  labels=np.stack((x%q,y%q)).T
  masks=[(labels[:,0]==a)&(labels[:,1]==b) for a,b in ids]
  totals=[int(base[mask].sum()) for mask in masks]
  assert totals==d['slice_base_totals'] and sum(totals)==sum(map(int,base))
  L=lcm(*totals)
  assert sum(d['slice_mass_integers'])==d['normalizer_sum'] and min(d['slice_mass_integers'])>=0
  layer=[(mask,(L//v)*c) for mask,v,c in zip(masks,totals,d['slice_mass_integers']) if c]
  div=L*sum(d['slice_mass_integers'])
 assert div>0 and sum(s*int(base[m].sum()) for m,s in layer)==div
 nums={}
 for u,digs in tags.items():
  hist=[0]*u[0]
  for mask,scale in layer:
   bins=np.zeros(u[0],dtype=np.int64)
   np.add.at(bins,digs[mask],base[mask])
   for i,z in enumerate(bins.tolist()):hist[i]+=scale*z
  nums[u]=max(hist)*S
 return nums,div
if args.repair_pilot or args.repair12:
 d=next(d for d in load('manifests/noncube_m12_global_manifest.json')['entries'] if d['rep']==[0,3,0,0,0] and d['t37']==5)
 r,t=tuple(d['rep']),d['t37']; q=d['slice_modulus']
 w,x,y,tags=geometry(r)
 stop=((x+26*y)%36==t).reshape(-1,3)
 base=(np.where(stop.sum(axis=1)==0,2,3)[:,None]*(~stop)*w[:,None]).ravel()
 ids=list(map(tuple,d['slice_labels']))
 if args.repair12:
  oldw=dict(zip(ids,d['slice_mass_integers']))
  oldt=dict(zip(ids,d['slice_base_totals']))
  oldq=q;q=12
  ids=sorted({(int(xx)%q,int(yy)%q) for xx,yy,b in zip(x,y,base) if b})
 masks=[(x%q==a)&(y%q==b) for a,b in ids]; totals=[int(base[m].sum()) for m in masks]
 if args.repair12:
  coarse=[(a%oldq,b%oldq) for a,b in ids]
  assert all(sum(t for t,c in zip(totals,coarse) if c==ab)==oldt[ab] for ab in oldt)
  origF=[F(oldw[ab]*t,oldt[ab]) for ab,t in zip(coarse,totals)]
  fac=lcm(*(v.denominator for v in origF))
  initial=[int(v*fac) for v in origF]
 else:
  assert totals==d['slice_base_totals']
  initial=d['slice_mass_integers']
 basis={}
 for u,g in tags.items():
  h=[]
  for mask in masks:
   bins=np.zeros(u[0],dtype=np.int64); np.add.at(bins,g[mask],base[mask]);h.append(bins.tolist())
  basis[u]=list(zip(*h))
 L=lcm(*totals)
 data={i:[(g,u,vs[i].numerator,vs[i].denominator) for g,u,vs in rows] for i in range(34)}
 far={i:[(g,u,vs[i].numerator,vs[i].denominator) for g,u,vs in tails] for i in range(34)}
 def objective(wlist,k):
  ws=[(L//v)*c for v,c in zip(totals,wlist)];ds=L*sum(wlist)
  nums={u:S*max(sum(c*w for c,w in zip(bin,ws)) for bin in hist) for u,hist in basis.items()}
  W=[[],[],[]];FAR=[0,0,0]
  for g,u,a,b in far[k]: FAR[g]=max(FAR[g],-(-(nums[u]*a)//(ds*b)))
  for g,u,a,b in data[k]: W[g].append(-(-(nums[u]*a)//(ds*b)))
  for g in range(3):W[g].extend([FAR[g]]*(2284-k))
  return max_splits(W,2284-k)
 orig=initial;cur=orig[:];v=objective(cur,27)[0]
 if args.repair12:
  # Discovery only; exact scorer below decides acceptance.
  from scipy.optimize import linprog
  N=2284-27; norm=np.array(totals,dtype=float); mats={u:np.array(rows)/norm for u,rows in basis.items()}
  ulist=sorted(mats); ui={u:i for i,u in enumerate(ulist)}; fmat=np.vstack([mats[u] for u in ulist])
  starts=np.cumsum([0]+[len(mats[u]) for u in ulist])
  dim=len(orig)
  arrays=[[(np.array([ui[u] for g,u,a,b in rr if g==k]),np.array([a/b for g,u,a,b in rr if g==k])) for k in range(3)] for rr in (data[27],far[27])]
  def oracle(w):
   allz=fmat@w; bestidx=[starts[i]+np.argmax(allz[starts[i]:starts[i+1]]) for i in range(len(ulist))]
   peak=allz[bestidx];grad=fmat[bestidx]
   W=[];G=[]
   for (ids,c),(tids,tc) in zip(*arrays):
    tf=peak[tids]*tc;t=tf.argmax()
    vals=np.r_[peak[ids]*c,np.full(N,tf[t])]
    i=np.argsort(-vals,kind='stable')[:N]
    piece=np.vstack((c[:,None]*grad[ids],np.tile(tc[t]*grad[tids[t]],(N,1))))[i]
    W.append(np.r_[0,np.cumsum(vals[i])]);G.append(np.vstack((np.zeros(dim),np.cumsum(piece,axis=0))))
   A,B,C=W;best=-1.;sp=(0,0,0);j=N
   for i in range(N+1):
    r=N-i;j=min(j,r)
    while j and (1-A[i])*(B[j]-B[j-1]) < C[r-j+1]-C[r-j]:j-=1
    k=r-j; z=A[i]+B[j]-A[i]*B[j]+C[k]
    if z>best:best=z;sp=i,j,k
   i,j,k=sp
   assert A[i]<1 and B[j]<1
   # B does not depend on the base distribution. Its constant is represented by
   # an all-ones linear form on the unit simplex.
   assert all(np.ptp(g)<1e-8 for g in G[1])
   cut=(1-B[j])*G[0][i]+G[2][k]+B[j]
   return best,cut
  center=np.array(orig,dtype=float)/sum(orig);w=center.copy();cuts=[];best=2.
  radius=.0005
  for step in range(45):
   z,cut=oracle(w);cuts.append(np.r_[cut,-1.])
   if z<best:
    best=z; center=w.copy()
    trial=list(map(int,np.rint(center*1000000000)))
    vv,sp=objective(trial,27)
    if vv<v:v=vv;cur=trial;print('m12 exact improvement',step,v,sp,flush=True)
   if v<S*S:break
   sol=linprog(np.r_[np.zeros(dim),1.],A_ub=cuts,b_ub=np.zeros(len(cuts)),A_eq=[np.r_[np.ones(dim),0]],b_eq=[1],bounds=[(max(0,x-radius),min(1,x+radius)) for x in center]+[(0,None)],method='highs')
   assert sol.success,sol
   w=sol.x[:dim]
 
 print('repair initial',v,cur,flush=True)
 for delta in (() if args.repair12 else (125000,250000,50000)):
  baseline=cur[:]
  for i in range(len(cur)):
   for j in range(len(cur)):
    if i==j or baseline[i]<delta: continue
    z=baseline[:];z[i]-=delta;z[j]+=delta
    vv,sp=objective(z,27)
    if vv<v:v=vv;cur=z;print('shift',delta,i,j,v,sp,flush=True)
    if v<S*S: break
   if v<S*S:break
  if v<S*S:break
 allk=[]
 for k in range(34):
  z,sp=objective(cur,k); allk.append([k,z,sp])
 print('repair result',v,cur,'all-k worst',max(allk,key=lambda x:x[1]),'pass',sum(z<S*S for k,z,sp in allk),flush=True)
 (root/('w3audit/occ_repair12_witness.json' if args.repair12 else 'w3audit/occ_repair_witness.json')).write_text(json.dumps({'label':'one phase budget 2284, not global','rep':r,'t37':t,'budget':2284,'m':q,'slices':ids,'totals':totals,'integer_weights':cur,'scores':allk},indent=2)+'\n')
 sys.exit(0)

if args.extension_pilot:
 e12={(tuple(d['rep']),d['t37']):d for d in load('manifests/noncube_m12_global_manifest.json')['entries']}
 pilots=[(tuple(worst[0]),worst[1]),((0,3,0,0,0),5),((0,3,10,0,0),4)]
 for r,t in pilots:
  d=e12[r,t]; mode='uniform_base' if 'slice_mass_integers' not in d else 'm12_saved'
  nums,ds=peak(r,t,mode,'pilot')
  for k in [0,19,27,33]:
   def cap(u,vs):v=vs[k];return -(-(nums[u]*v.numerator)//(ds*v.denominator))
   W=[[],[],[]];far=[0,0,0]
   for g,u,s in tails:far[g]=max(far[g],cap(u,s))
   for g,u,s in rows:W[g].append(cap(u,s))
   for g in range(3):W[g].extend([far[g]]*(2284-k))
   print('PILOT frozen law only',r,t,k,max_splits(W,2284-k),flush=True)
 if not args.scores: sys.exit(0)

samples=cases if args.all else [worst,cases[0],next(c for c in cases if c[5]=='m4_saved'),*[c for c in cases if c[5]=='m4_fresh_lp' and laws[c[6]]['solved_for_k']==c[2]]]
def check_case(case):
 rep,t,k,z,sp,m,l=case
 nums,ds=peak(tuple(rep),t,m,l)
 def cap(u,vs):v=vs[k];return -(-(nums[u]*v.numerator)//(ds*v.denominator))
 W=[[],[],[]];far=[0,0,0]
 for g,u,s in tails:far[g]=max(far[g],cap(u,s))
 for g,u,s in rows:W[g].append(cap(u,s))
 for g in range(3):W[g].extend([far[g]]*(total-k))
 z2,sp2=max_splits(W,total-k)
 assert z==z2 and tuple(sp)==sp2,(rep,t,k,m,(z,sp),(z2,sp2))
 return z2,sp2
def check_batch(batch):
 for case in batch:check_case(case)
 return len(batch),batch[0][0],max(batch,key=lambda x:x[3])[3]
if args.all and args.workers>1:
 from concurrent.futures import ProcessPoolExecutor
 size=408;batches=[samples[i:i+size] for i in range(0,len(samples),size)]
 checked=0
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  for n,rep,z in pool.map(check_batch,batches):
   checked+=n;print(checked,rep,z,flush=True)
 assert checked==len(samples)
else:
 for serial,case in enumerate(samples,1):
  result=check_case(case)
  if not args.all or serial%408==0: print(serial,case[:3],case[5],(case[3],case[4]),result,flush=True)
print('exact supplied-table score and split replay PASS',len(samples),flush=True)
