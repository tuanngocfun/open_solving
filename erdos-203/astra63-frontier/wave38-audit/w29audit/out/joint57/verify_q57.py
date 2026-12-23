from collections import Counter
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from functools import lru_cache
from math import comb,gcd,prod
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[3]
# Path layout from previous audits; the hash manifests and archived data are part of the input, not trusted computation.
D=ROOT/'w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine'
sys.path.insert(0,str(D))
import w15b03_affine_intersections as aff
J=json.load(open(ROOT/'w28audit/bundles/wave23/W23C-02_rhomap_sweep/w23c02_lp_rhomap_and_deg3_results.json'))
RHO=json.load(open(ROOT/'w17audit/deliver/rho_table.json'))
K=json.load(open(ROOT/'w21audit/work/lp/constraints.json'))
L=json.load(open(ROOT/'w21audit/work/lp/conditional_moments.json'))
ETA=F(2257,5184); D0=1/ETA; N=144**2
def need(x,label):
 if not x: raise RuntimeError(label)
def exponents(r,limit=10**6):
 x=1;a=0
 while x<=limit:
  yield a,x
  x*=r;a+=1
def prime(n):
 if n<2:return False
 for p in range(2,__import__('math').isqrt(n)+1):
  if n%p==0:return False
 return True
def grad(p,e,r,k):
 m=gcd(e,r**k)
 if m==1:return (1,0,0)
 x,y=pow(2,e//m,p),pow(3,e//m,p)
 if pow(x,m//r,p)!=1:
  return (m,1,next(i for i in range(m) if pow(x,i,p)==y))
 need(pow(y,m//r,p)!=1,'gradient order')
 return (m,next(i for i in range(m) if pow(y,i,p)==x),1)
candidates=[]; good=[]
for (a,A),(b,B),(c,C),(d,D) in product(*(list(exponents(r)) for r in (2,3,5,7))):
 e=A*B*C*D
 if e>10**6 or not (c or d):continue
 for i in (1,2):
  if i==1 and not(a>=1 and not(a>=3 and b>=1)):continue
  if i==2 and not((a>=2 and b>=1) or (a==0 and b==0)):continue
  candidates.append((e,i))
  p=i*e+1
  if not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1:continue
  if any(e%r==0 and pow(2,e//r,p)==1 and pow(3,e//r,p)==1 for r in (2,3,5,7)):continue
  good.append((p,e,i,a,b,c,d,grad(p,e,2,4),grad(p,e,3,2),grad(p,e,5,c),grad(p,e,7,d)))
good.sort(key=lambda x:(x[1],x[2]));tail=F(77,64)-F(sum(10**18//e for e,i in candidates),10**18)
need((len(candidates),len(good),tail)==(1089,228,F(349734742031534,10**18)),'census')
print('independent census',len(candidates),len(good),'tail',tail,flush=True)
grps=[[g for g in good if g[3]<=4 and g[4]<=2 and g[5:7]==z] for z in ((1,0),(0,1),(1,1),(2,0),(0,2))]
need(list(map(len,grps))==[6,8,7,3,3],'group census')
@lru_cache(None)
def H(m,gs):
 return tuple((k,l) for k in range(m) for l in range(m) if all((u*k+v*l)%mod==0 for mod,u,v in gs))
def sub(gs,i,m):return H(m,tuple(sorted(set(g[i] for g in gs if g[i][0]>1))))
@lru_cache(None)
def cap(h2,h3):
 return aff.compute_exact_alpha_for_H(h2,h3)*D0
def moments(gs):
 h2,h3=sub(gs,7,16),sub(gs,8,9)
 un=F(len(h2)*len(h3),N)
 return un,un*cap(h2,h3)
def lb(g,h,r):
 m,u,v=g;M,U,V=h
 return F(1,m*M) if m==1 or M==1 or (u*V-U*v)%r else F(0)
def occupancy_term(st,spec):
 return prod(comb(n,k) for n,k in zip(st,spec))
def row_subsets(spec):
 return (tuple(g for grp in gs for g in grp) for gs in product(*(combinations(grp,n) for grp,n in zip(grps,spec))))
eq=K['eq_specs'];eqB=list(map(F,K['b_eq_exact']))
for spec,b in zip(eq,eqB):
 need(sum(moments(g)[0] for g in row_subsets(spec))==b,'eq moment '+str(spec))
print('6/6 equality bounds rebuilt',flush=True)
for (spec,sgn),b in zip(K['ub_specs'],map(F,K['b_ub_exact'])):
 if sgn==1:
  # count zero-offset affine intersection direct; avoid expensive alpha for degree4.
  z=sum(F(len(sub(gs,7,16))*len(sub(gs,8,9)),N) for gs in row_subsets(spec))
 else:
  need(sum(spec)==2,'lower degree')
  z=-sum(lb(g[7],h[7],2)*lb(g[8],h[8],3) for g,h in row_subsets(spec))
 need(z==b,'uncond bound '+str(spec))
print('133/133 signed moment bounds rebuilt',flush=True)
cs=L['specs']+J['part2_conditional_moments_deg3']['deg3_specs'];cb=list(map(F,L['B']+J['part2_conditional_moments_deg3']['deg3_B_exact']))
for spec,b in zip(cs,cb):
 need(sum(moments(g)[1] for g in row_subsets(spec))==b,'cond moment '+str(spec))
print('55/55 conditional bounds rebuilt with inherited anchor-orbit alpha routine',flush=True)
rhomap={(v['A'],v['B']):F(v['rho_exact']) for v in RHO['buckets'].values()}
used={g[0] for grp in grps for g in grp}
extra=tail*D0
for g in good:
 if g[0] in used:continue
 h2,h3=sub((g,),7,16),sub((g,),8,9)
 extra+=min(cap(h2,h3),rhomap[min(g[3],4),min(g[4],2)])/g[1]
need(extra==F(J['part1_rhomap_extra_safe_audit']['extra_safe_ON_m1_exact']),'extra cap')
print('201/201 extra per-row cap and tail replay PASS',extra,flush=True)
def hunter(gs,group):
 n=len(gs)
 if not n:return F(0)
 ix,r=(9,5) if group in (0,3) else (10,7)
 mass=(F(1,gs[0][9][0])*F(1,gs[0][10][0])) if group==2 else F(1,gs[0][ix][0])
 edges=[]
 for a,b in combinations(range(n),2):
  g,h=gs[a],gs[b]
  x=lb(g[9],h[9],5)*lb(g[10],h[10],7) if group==2 else lb(g[ix],h[ix],r)
  edges.append((x,a,b))
 parent=list(range(n))
 def find(a):
  while parent[a]!=a:a=parent[a]
  return a
 gain=0
 for wt,a,b in sorted(edges,reverse=True):
  a,b=find(a),find(b)
  if a!=b:parent[a]=b;gain+=wt
 return min(F(1),n*mass-gain)
ht=[[max(hunter(gs,i) for gs in combinations(grp,k)) for k in range(len(grp)+1)] for i,grp in enumerate(grps)]
st=list(product(*(range(len(g)+1) for g in grps)));need(st==list(map(tuple,K['states'])),'state ordering')
alpha=[]
for a,b,c,d,e in st:
 a5=min(F(1),ht[0][a]+ht[3][d]);a7=min(F(1),ht[1][b]+ht[4][e])
 alpha.append(min(F(1),1-(1-a5)*(1-a7)+ht[2][c]))
need(alpha==list(map(F,K['alpha_exact'])),'hunter objective')
print('8064/8064 objective states rebuilt via Kruskal',flush=True)
table=J['part3_tightened_lp_sweep']['table']; B=[ETA]+eqB+list(map(F,K['b_ub_exact']))+[ETA*x for x in cb];E=7
specs=[(x,1) for x in eq]+K['ub_specs'];min_slacks=[]
for row in table:
 d=F(row['delta']); y=list(map(F,row['dual_exact']));need(len(y)==len(B)==195,'dual length');need(all(v>=0 for v in y[E:]),'nonnegative')
 smin=None
 for u,a in zip(st,alpha):
  dead=sum(yj*sgn*occupancy_term(u,s) for yj,(s,sgn) in zip(y[1:140],specs) if yj)
  live=dead+y[0]+sum(yj*occupancy_term(u,s) for yj,s in zip(y[140:],cs) if yj)
  gap=min(dead,live-max(F(0),(a-d)/(1-d))/ETA);smin=gap if smin is None else min(smin,gap)
 need(smin>=0,'dual violation')
 raw=sum(x*b for x,b in zip(y,B));need(raw==F(row['raw_lp_deg3_exact']),'raw mismatch')
 total=min(F(1),raw+extra/(1-d));need(total==F(row['rhomap_ON']['total_exact']),'total mismatch')
 print('delta',d,'16128/16128 dual columns PASS','total',total,'ceil24',-(-total.numerator*10**24//total.denominator),flush=True)
