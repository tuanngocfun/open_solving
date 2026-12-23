from fractions import Fraction as F
from pathlib import Path
from itertools import product,combinations
from math import gcd,comb,prod,isqrt
import json
ROOT=Path(__file__).resolve().parents[4]
P=ROOT/'w32audit/out/q57_frontier'
def rd(p):return json.loads(p.read_text())
def need(a,msg):
 if not a:raise RuntimeError(msg)
K=rd(ROOT/'w21audit/work/lp/constraints.json')
L=rd(ROOT/'w21audit/work/lp/conditional_moments.json')
J=rd(ROOT/'w28audit/bundles/wave23/W23C-02_rhomap_sweep/w23c02_lp_rhomap_and_deg3_results.json')
D=rd(P/'dual.json'); R=rd(P/'refinement.json')
def powers(r):
 o=[];i=0
 while r**i<=10**6:o.append((i,r**i));i+=1
 return o
def prime(n):
 return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def normal(p,e,r,j):
 d=r**j
 x=pow(2,e//d,p);y=pow(3,e//d,p)
 if pow(x,d//r,p)!=1:
  t=next(t for t in range(d) if pow(x,t,p)==y);return d,1,t
 t=next(t for t in range(d) if pow(y,t,p)==x);return d,t,1
G=[[] for _ in range(5)]
key=[(1,0),(0,1),(1,1),(2,0),(0,2)]
for (a,A),(b,B),(c,C),(d,V) in product(*(powers(r) for r in (2,3,5,7))):
 if a>4 or b>2 or (c,d) not in key:continue
 e=A*B*C*V
 for i in (1,2):
  if i==1 and not(a>=1 and not(a>=3 and b>=1)):continue
  if i==2 and not((a>=2 and b>=1)or(a==0 and b==0)):continue
  p=i*e+1
  if not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(e%r==0 and pow(2,e//r,p)==pow(3,e//r,p)==1 for r in (2,3,5,7)):continue
  G[key.index((c,d))].append((normal(p,e,5,c) if c else (1,0,0),normal(p,e,7,d) if d else (1,0,0)))
need(list(map(len,G))==[6,8,7,3,3],'group counts')
def trans(a,b,q):return (a[1]*b[2]-a[2]*b[1])%q!=0
def inter(a,b,q):
 return F(1,a[0]*b[0]) if trans(a,b,q) else F(0)
def mst(U,weight):
 if not U:return F(0)
 A={0};B=set(range(1,len(U)));tot=F(0)
 while B:
  w,j=max((weight(U[i],U[j]),j) for i in A for j in B)
  A.add(j);B.remove(j);tot+=w
 return tot
def pure_cap(U,t):
 q=[5,7][t];A=[g[t] for g in U]
 return min(F(1),sum((F(1,g[0]) for g in A),F(0))-mst(A,lambda g,h:inter(g,h,q)))
def mixed_cap(U):
 return min(F(1),F(len(U),35)-mst(U,lambda a,b:inter(a[0],b[0],5)*inter(a[1],b[1],7)))
def caps(t):
 x,z=(0,3) if t==0 else (1,4)
 return {(i,j):max(pure_cap(a+b,t) for a in combinations(G[x],i) for b in combinations(G[z],j)) for i in range(len(G[x])+1) for j in range(len(G[z])+1)}
p5,p7=caps(0),caps(1)
h=[max(mixed_cap(U) for U in combinations(G[2],k)) for k in range(8)]
ST=list(product(*[range(len(g)+1) for g in G]))
need(ST==list(map(tuple,K['states'])),'state order')
alpha=[]
for a,b,c,d,e in ST:
 u,v=p5[a,d],p7[b,e]
 # Joint Hunter always at least as good as independent two-group Hunter,
 # unless min clipping; independently use their min explicitly.
 u=min(u,p5[a,0]+p5[0,d]);v=min(v,p7[b,0]+p7[0,e])
 caps=[]
 for m in G[2]:
  z=[]
  for t,q,x,y,ns,nd in [(0,5,0,3,a,d),(1,7,1,4,b,e)]:
   facts=[F(0)]
   for j,n,dep in [(x,ns,1),(y,nd,2)]:
    if n>sum(1 for g in G[j] if not trans(m[t],g[t],q)):facts.append(F(1,q**dep))
   z.append(max(facts))
  caps.append(F(1,35)*(1-z[0])*(1-z[1]))
 w=min(h[c],sum(sorted(caps,reverse=True)[:c]))
 alpha.append(min(F(1),u+v-u*v+w))
need(alpha==list(map(F,R['new'])),'objective mismatch')
old=list(map(F,R['old']));need(sum(x<y for x,y in zip(alpha,old))==4670 and max(y-x for x,y in zip(alpha,old))==F(21752,300125),'refinement count')
print('objective exact all 8064 via independent Prim tree and fresh groups')
eta=F(2257,5184);d=F(D['delta']);y=list(map(F,D['dual_exact']))
B=[eta]+list(map(F,K['b_eq_exact']))+list(map(F,K['b_ub_exact']))+[eta*F(x) for x in L['B']+J['part2_conditional_moments_deg3']['deg3_B_exact']]
need(len(y)==len(B)==195 and all(x>=0 for x in y[7:]),'signs/length')
S=[(x,1) for x in K['eq_specs']]+K['ub_specs']
C=L['specs']+J['part2_conditional_moments_deg3']['deg3_specs']
def mom(u,s):return prod(comb(n,k) for n,k in zip(u,s))
mn=None
for st,a in zip(ST,alpha):
 dead=sum(z*sgn*mom(st,s) for z,(s,sgn) in zip(y[1:140],S) if z)
 live=dead+y[0]+sum(z*mom(st,s) for z,s in zip(y[140:],C) if z)
 gap=min(dead,live-max(F(0),(a-d)/(1-d))/eta)
 mn=gap if mn is None else min(mn,gap)
need(mn>=0 and mn==F(D['min_slack_exact']),'dual slack')
raw=sum(x*b for x,b in zip(y,B))
extra=F(J['part1_rhomap_extra_safe_audit']['extra_safe_ON_m1_exact'])
total=min(F(1),raw+extra/(1-d))
prior=F(J['part3_tightened_lp_sweep']['table'][0]['rhomap_ON']['total_exact'])
need(raw==F(D['dual_obj_exact']) and total==F(D['total_exact']) and prior==F(D['prior_total']),'objective')
need(-(-total.numerator*10**24//total.denominator)==D['total_ceil24'],'ceil')
gain=prior-total
need(gain.numerator*10**24//gain.denominator==D['gain_floor24'],'gain')
print('16128 exact dual column inequalities PASS; min slack',mn)
print('ceiling',D['total_ceil24'],'gain floor',D['gain_floor24'])
