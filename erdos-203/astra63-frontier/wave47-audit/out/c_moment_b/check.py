import json,sys,importlib.util,itertools,collections,math
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('candidate',BASE/'d_m3/moment_full.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
sys.path.insert(0,str(BASE/'r_mutation'))
from gate import canon
Q=29
def require(a,s):
 if not a:raise ValueError(s)
def roots(e,n):
 return [x for x in range(Q) if sum((-1)**j*e[j]*pow(x,n-j,Q) for j in range(n+1))%Q==0]
def cover(rec):
 a,b,c,d,k=rec['canon'];sz=[Q-a,Q-b,c,d]; S=[roots(e,n) for e,n in zip(rec['example'],sz)]
 require(list(map(len,S))==sz,'root count')
 A,B,C,D=map(set,S)
 require(all((x+y)%Q in C or (x+k*y)%Q in D for x in A for y in B),'false cover')
 return {'canon':rec['canon'],'A':S[0],'B':S[1],'C':S[2],'D':S[3]}
# transform actual W46 positive controls into canonical slope form via basis inversion
def transformed(r):
 A,B,C,D=[set(r[x]) for x in ('A_c','B_c','C','D')]; k=(r.get('alpha_beta_c_d_m') or r['rep_c_d_m'])[-1]
 # For any permutation, normalize x'=c0 old L_i, y'=c1 old L_j, then L_k is x'+y'.
 S=[A,B,C,D];V=[(1,0),(0,1),(1,1),(1,k)]
 def det(u,v):return (u[0]*v[1]-u[1]*v[0])%Q
 for i,j,l,n in itertools.permutations(range(4)):
  detij=det(V[i],V[j]); inv=pow(detij,-1,Q)
  c0=det(V[l],V[j])*inv%Q; c1=det(V[i],V[l])*inv%Q
  a0=det(V[n],V[j])*inv%Q; a1=det(V[i],V[n])*inv%Q
  z=c0*pow(a0,-1,Q)%Q; newk=z*a1*pow(c1,-1,Q)%Q
  if [len(S[i]),len(S[j]),len(S[l]),len(S[n]),newk]!=r['canon']:continue
  R=[{x*c0%Q for x in S[i]},{y*c1%Q for y in S[j]},set(S[l]),{x*z%Q for x in S[n]}]
  return R
 raise RuntimeError('canonical transform not found')
def eval_cover(r,S):
 A,B,C,D=map(set,S)
 A=set(range(Q))-A;B=set(range(Q))-B
 require(all((x+y)%Q in C or (x+r['canon'][-1]*y)%Q in D for x in A for y in B),'control transform false')
# independent root polynomial reconstruction of 5 positives
reported=json.loads((BASE/'d_m3/moment_full_results.json').read_text())
require(len(reported)==57 and len({tuple(r['canon']) for r in reported})==57,'rows')
live=[cover(r) for r in reported if r['status']=='LIVE']
print('direct independent root reconstruction:',len(live),flush=True)
Path(__file__).with_name('live_roots.json').write_text(json.dumps(live,indent=2))
# Verify transformation and candidate classification on all W46 positive controls, independent cover test.
for i,r in enumerate(m.DATA['new_witnesses']):
 S=transformed(r);eval_cover(r,S)
 A,B,C,D=map(set,S)
 A=set(range(Q))-A;B=set(range(Q))-B
 mval=r['canon'][-1]
 dx=-sum(A)*pow(len(A),-1,Q)%Q;dy=-sum(B)*pow(len(B),-1,Q)%Q
 T=[{(x+d)%Q for x in E} for E,d in zip((A,B,C,D),(dx,dy,dx+dy,dx+mval*dy))]
 e=[[1, sum(E)%Q,*m.es(sorted(E))] for E in T]
 require(e[0][1]==e[1][1]==0,'centering failed')
 # Explicit interpolation weighted sums are identically zero for known positive controls.
 H=[]
 for E in T[:2]:
  H.append([sum(pow(x,n,Q)*pow(math.prod((x-y)%Q for y in E if x!=y)%Q,-1,Q) for x in E)%Q for n in range(2*Q)])
 for w in range(1,min(max(map(len,T)),10)+1):
  for u in range(w+1):
   val=0
   for dc in range(min(w,len(T[2]))+1):
    for dd in range(min(w-dc,len(T[3]))+1):
     for t in range(len(T[2])+len(T[3])-dc-dd+1):
      z=len(T[2])+len(T[3])-dc-dd-t
      val+=(-1)**(dc+dd)*e[2][dc]*e[3][dd]*m.poly(len(T[2])-dc,len(T[3])-dd,mval,t)*H[0][t+u]*H[1][z+w-u]
   require(val%Q==0,'moment positive control fails')
 print('positive control',i+1,'interpolation PASS',flush=True)
print('all controls tested',flush=True)
# instrument stale-variable invariant; candidate must have higher columns zero each h call.
orig=m.h
def h_guard(e,w):
 require(all(x==0 for x in e[w:]),'stale variable in RHS')
 return orig(e,w)
m.h=h_guard
for r in reported:
 result=m.check(r)
 require(result['status']==r['status'],'replay mismatch')
 print('replay',r['canon'],result['status'],flush=True)
