import json,itertools as I,math,collections
from pathlib import Path
P=Path(__file__).resolve().parents[1];q=31
def load(d,f):return json.loads((P/d/f).read_text())
def req(x,m):
 if not x:raise ValueError(m)
ps=list(I.permutations(range(4)))
def determinant(a,b):return a[0]*b[1]-a[1]*b[0]
def transform(m,p):
 u,v,w,z=[((1,0),(0,1),(1,1),(1,m))[i] for i in p]
 inv=pow(determinant(u,v)%q,-1,q)
 # Coordinates of third and fourth normals in basis u,v.
 W=(determinant(w,v)*inv%q,determinant(u,w)*inv%q)
 Z=(determinant(z,v)*inv%q,determinant(u,z)*inv%q)
 # scale basis coordinates X'=W0*X,Y'=W1*Y.
 return (Z[1]*pow(W[1],-1,q)*W[0]*pow(Z[0],-1,q))%q
Ms={m:[transform(m,p) for p in ps] for m in range(2,q)}
def orbit(t):return {tuple(t[i] for i in p)+(m,) for p,m in zip(ps,Ms[t[-1]])}
def canon(t):return min(orbit(t),key=lambda z:(tuple(-v for v in z[:4]),z[4]))
def H(t):
 a,b,c,d,m=t; k=q-1-a
 return sum(math.comb(c,i)*math.comb(d,k-i)*pow(m,d-k+i,q) for i in range(c+1) if 0<=k-i<=d)%q
U=set()
for a in range(1,q):
 for b in range(1,a+1):
  for c in range(1,b+1):
   d=60-a-b-c
   if not 1<=d<=c:continue
   for m in range(2,q):
    t=(a,b,c,d,m)
    if H(t)==0:
     o=orbit(t)
     if all(H(z)==0 for z in o):U.add(canon(t))
C=load('x_q31','census.json');orig=set(map(tuple,C['H_blind']))
req(U==orig and len(U)==734,'census mismatch')
def covered(t,S,m=None,centered=False):
 if m is None:m=t[-1]
 req(2<=m<q,'invalid slope')
 S=[set(x) for x in S]
 req(all(all(0<=x<q for x in xset) for xset in S),'offset range')
 if centered: S[0]=set(range(q))-S[0];S[1]=set(range(q))-S[1]
 req(sum(map(len,S))==60,'line count')
 req(canon(tuple(map(len,S))+(m,))==t,'canon mismatch')
 req(all(x in S[0] or y in S[1] or (x+y)%q in S[2] or (x+m*y)%q in S[3] for x in range(q) for y in range(q)),'uncovered')
 return [sorted(x) for x in S]
def roots(e,n):return [x for x in range(q) if sum((-1)**j*e[j]*pow(x,n-j,q) for j in range(n+1))%q==0]
par={}
for r in range(1,16):
 for s in range(r,16):
  S=[range(2*r,q),range(2*s,q),[(2*j+1)%q for j in range(r+s-1)],[2*j%q for j in range(-(s-1),r)]]
  t=canon(tuple(map(len,S))+(30,))
  par[t]={'m':30,'offsets':covered(t,S,30),'source':'parity'}
req(set(par)==set(map(tuple,C['parity'])) and len(par)==113,'parity mismatch')
registry={k:dict(v,status='COVER') for k,v in par.items()}
prior=load('x_q31','moment31_results.json')
merged=load('x_q31_full','full31_results.json')
finals=load('x_q31_finals','finals31_results.json')
chosen=set(map(tuple,json.loads(Path(__file__).with_name('final55_input.json').read_text())))
initial={tuple(r['canon']) for r in merged[:391]}
remaining=U-set(par)-{tuple(r['canon']) for r in prior}-initial
req(len(initial)==391 and remaining==chosen=={tuple(r['canon']) for r in finals},'final input selection mismatch')
req({tuple(r['canon']):r for r in merged[391:]}=={tuple(r['canon']):r for r in finals},'final merged record mismatch')
print('Final 55 pinned input = original 446 minus first 391; exact consolidated record equality PASS')
timeouts=set();notrun=set()
for folder,file in [('x_q31','moment31_results.json'),('x_q31_full','full31_results.json'),('x_q31_finals','finals31_results.json')]:
 records=load(folder,file);seen=set();stats=collections.Counter()
 for rec in records:
  t=tuple(rec['canon']);s=rec['status'];req(t in U and t not in seen,'record invalid');seen.add(t);stats[s]+=1
  if s=='TIMEOUT':timeouts.add(t);continue
  if s in ('NOT_RUN','NOTRUN','UNRUN'):notrun.add(t);continue
  if t in registry:
   req(folder=='x_q31_finals' and registry[t]['status']==('NO COVER' if s=='ELIM' else 'COVER'),'overlap conflict')
   # finals now copied into consolidated full results, inspect duplicate separately.
   continue
  if s=='ELIM':registry[t]={'status':'NO COVER','source':folder}
  elif s=='LIVE':
   sizes=[q-t[0],q-t[1],*t[2:4]]
   S=[roots(e,n) for e,n in zip(rec['example'],sizes)]
   req([len(x) for x in S]==sizes,'root lengths')
   registry[t]={'status':'COVER','source':folder,'m':t[-1],'offsets':covered(t,S,centered=True)}
  else:raise ValueError(s)
 print(folder,len(records),dict(stats))
for w in load('x_q31_full','cycle_witnesses.json'):
 t=tuple(w['canon']);m=w['m'];S=covered(t,[w[k] for k in ['A_c','B_c','C','D']],m)
 if t not in registry:registry[t]={'status':'COVER','source':'cycle','m':m,'offsets':S}
 else:req(registry[t]['status']=='COVER','cycle conflict')
req(set(registry)==U,'registry incomplete')
req(all(registry[t]['status']=='COVER' for t in timeouts),'timeout not rescued')
req(len(timeouts)==7,'timeout count')
print('734 census exact; 113 parity, all 7 timeouts exact witnesses; registry',collections.Counter(r['status'] for r in registry.values()))
print('source counts',collections.Counter((r['source'],r['status']) for r in registry.values()))
Path(__file__).with_name('registry.json').write_text(json.dumps([dict(canon=k,**r) for k,r in sorted(registry.items())],indent=2))
