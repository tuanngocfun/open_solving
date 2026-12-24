from pathlib import Path
import itertools as I, math,json,sys,collections
base=Path(__file__).resolve().parents[1]; src=base.parent/'src'
sys.path.insert(0,str(base/'r_mutation'))
from gate import canon as canonical
Q=29
def check(x,msg):
 if not x: raise ValueError(msg)
def canon(a):return canonical(a[:4],a[4])
def h(a):
 x,y,c,d,m=a;i=28-x
 # coefficient of X^i in (X+1)^c(X+m)^d
 return sum(math.comb(c,i-j)*math.comb(d,j)*pow(m,d-j,Q) for j in range(max(0,i-c),min(d,i)+1))%Q
def orbit(a):
 V=[(1,0),(0,1),(1,1),(1,a[4])]
 def det(i,j):
  x,y=V[i];u,v=V[j];return (x*v-y*u)%Q
 return {(a[i],a[j],a[k],a[l],det(i,l)*det(j,k)*pow(det(j,l)*det(i,k)%Q,-1,Q)%Q) for i,j,k,l in I.permutations(range(4))}
universe=set()
for d in range(1,15):
 for c in range(d,29):
  for b in range(c,29):
   a=56-b-c-d
   if b<=a<=28:
    for m in range(2,29):
     key=(a,b,c,d,m)
     if h(key)==0 and all(h(x)==0 for x in orbit(key)):universe.add(canon(key))
check(len(universe)==562,'universe count')
registry={}
def add(k,r):
 check(k not in registry and k in universe,('duplicate or outside',k))
 registry[k]={'canon':list(k),**r}
def witness(A,B,C,D,m,group,store=True):
 S=list(map(set,(A,B,C,D)))
 check(all(len(x)==len(set(x)) and all(type(t) is int and 0<=t<Q for t in x) for x in (A,B,C,D)),'bad line list')
 check(sum(map(len,S))==56,'bad line count')
 check(all(x in S[0] or y in S[1] or (x+y)%Q in S[2] or (x+m*y)%Q in S[3] for x,y in I.product(range(Q),repeat=2)), 'uncovered')
 k=canonical(list(map(len,S)),m)
 if store and k not in registry:add(k,{'status':'COVER','group':group,'lines':list(map(sorted,S)),'slope':m})
 return k
for r in range(1,15):
 for t in range(r,15):
  witness(list(range(2*r,Q)),list(range(2*t,Q)),[(2*j+1)%Q for j in range(r+t-1)],[2*j%Q for j in range(1-t,r)],Q-1,'W44')
b=json.loads(next((src/'w45').glob('W45_S10*/*.json')).read_text())
c=json.loads(next((src/'w46').glob('W46_S10*/*.json')).read_text())
oldkeys={tuple(r['canon']) for r in b['orbit_records']};check(len(oldkeys)==198,'W45 keys')
oldelims={tuple(r['canon']) for r in b['orbit_records'] if not r['status'].startswith('OPEN')}
elim44=universe-oldkeys-set(registry)
for r in b['new_2x_odd_d1_family_witnesses']:
 a,beta,cc,d,m=r['alpha_beta_c_d_m']
 k=witness(list(range(a,Q)),list(range(beta,Q)),list(range(1,cc+1)),[0],m,'W45',r['in_198_w44_survivors'])
 check(k==tuple(r['canon']),'W45 family key')
for r in b['extra_2xk_single_cycle_witnesses_in_198']:
 a,beta,cc,d,m=r['perm']; y=0;C=[];D=[]
 for _ in range(cc):C.append(y);y=(y-1)%Q
 for _ in range(d):D.append(y);y=(y-pow(m,-1,Q))%Q
 check(y==0 and len(set(C+D))==29-beta,'cycle')
 k=witness(list(range(2,Q)),sorted(set(range(Q))-set(C+D)),C,[m*y%Q for y in D],m,'W45')
 check(k==tuple(r['canon']),'W45 cycle key')
for r in c['new_witnesses']:
 m=(r.get('alpha_beta_c_d_m') or r['rep_c_d_m'])[-1]
 check(witness(r['A_c'],r['B_c'],r['C'],r['D'],m,'W46')==tuple(r['canon']),'W46 key')
for r in json.loads((base/'c_moment_b/live_roots.json').read_text()):
 m=r['canon'][-1]
 check(witness(sorted(set(range(Q))-set(r['A'])),sorted(set(range(Q))-set(r['B'])),r['C'],r['D'],m,'NEW')==tuple(r['canon']),'new key')
counts=collections.Counter(r['group'] for r in registry.values())
check(counts=={'W44':98,'W45':44,'W46':56,'NEW':5},counts)
elim46={tuple(r['canon']) for r in c['m2m4_m6_check']['eliminated']}
prior=[json.loads(l) for l in (base/'q29_prior/results.jsonl').open()]
expected=elim44|oldelims|elim46
check(len(elim44)==266 and len(oldelims)==12 and len(elim46)==29 and len(expected)==307,'prior groups')
check(len(prior)==307 and {tuple(r['canon']) for r in prior}==expected,'prior key equality')
for r in prior:
 k=tuple(r['canon']);check(r['status']=='ELIM' and r['example'] is None,'prior classification')
 add(k,{'status':'ELIM','group':'W44' if k in elim44 else 'W45' if k in oldelims else 'W46','replay_counts':r['count']})
new=json.loads((base/'d_m3/moment_full_results.json').read_text())
check(len(new)==57 and {tuple(r['canon']) for r in new}=={tuple(r['canon']) for r in c['still_open_orbits']},'new replay keys')
for r in new:
 k=tuple(r['canon'])
 if r['status']=='ELIM':
  check(r['example'] is None,'unexpected example'); add(k,{'status':'ELIM','group':'NEW','replay_counts':r['count']})
 else:
  check(r['status']=='LIVE' and registry[k]['group']=='NEW' and registry[k]['status']=='COVER','new live mismatch')
check(set(registry)==universe,'registry gap')
cnt=collections.Counter((r['group'],r['status']) for r in registry.values());print(cnt)
check(cnt=={('W44','COVER'):98,('W45','COVER'):44,('W46','COVER'):56,('NEW','COVER'):5,('W44','ELIM'):266,('W45','ELIM'):12,('W46','ELIM'):29,('NEW','ELIM'):52},'final count')
Path(__file__).with_name('registry.json').write_text(json.dumps([registry[k] for k in sorted(registry)],indent=2)+'\n')
print('PASS 562 strict-H-blind orbits: 203 direct covers, 359 moment eliminations replayed; disjoint complete registry')
