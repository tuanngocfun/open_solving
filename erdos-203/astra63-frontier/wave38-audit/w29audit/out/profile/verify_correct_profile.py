from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
from collections import Counter,defaultdict
import json,runpy
root=Path(__file__).resolve().parents[2]; m=runpy.run_path(str(root/'Wave29/scripts/prototype_coupled_profile.py')); rows=(41,61,9721,11,31,241); d=F(3,20); M=24; E=1944
h=lambda n: max(F(0),F(n,25)-d)/(1-d)
profiles={}; projected={}; exact_total=F(0)
for p in rows:
 e=lcm(m['ord_mod'](2,p),m['ord_mod'](3,p));a= m['v_p'](e,2); b=m['v_p'](e,3); u=e//(2**a*3**b); base=2**a*3**b
 pow2=[pow(2,u*k,p) for k in range(base)]; pow3=[pow(3,u*k,p) for k in range(base)]; counts={}; n=lcm(M,base)//M
 # in each full mod24 pair, exact count of compatible lifts in both exponents
 for k in range(M):
  A=Counter(pow2[(k+t*M)%base] for t in range(n))
  for l in range(M):
   B=Counter(pow3[(l+t*M)%base] for t in range(n)); c=sum(v*B.get(pow(z,-1,p),0) for z,v in A.items());counts[k,l]=F(c,n*n)
 if sum(counts.values())/M**2 != F(1,base): raise RuntimeError('marginal incorrect')
 profiles[p]=counts; projected[p]=m['q5_line_mask'](p,e)
 # Compare original mistaken 24-cell grid entries with correct conditional over the intended asymmetric cells.
 old,_,_,_=m['base_hit_mask_grid'](p,e,8,3)
 correct00=sum(counts[k,l] for k in range(0,M,8) for l in range(0,M,3))/24
 print('prime',p,'base_order',base,'prototype_00',old[0,0],'correct_asymmetric_00',correct00,'marginal_proto',sum(old.values())/24,'marginal_correct',F(1,base))
coarse=defaultdict(F); risk=[]; sat=F(0)
for k in range(M):
 for l in range(M):
  mask=0
  for p in rows:
   if p==9721:continue
   v=profiles[p][k,l]
   if v not in (0,1):raise RuntimeError('non-deterministic low row')
   if v:mask|=projected[p]
  a=mask.bit_count();b=(mask|projected[9721]).bit_count();t=profiles[9721][k,l]
  value=(1-t)*h(a)+t*h(b);risk.append(value);coarse[k%8,l%3]+=value/24
  sat+=(1-t)*(a==25)+t*(b==25)
mean=sum(risk)/len(risk);mn,mx=m['greedy_reweight'](risk); n2,m2=m['greedy_reweight'](list(coarse.values()))
result={'scope':'six genuine q5 rows, all targets 1, no anchors or all-offset theorem','correct_base_grid':'(Z/24Z)^2, exact lifts for p9721','mean_charge':str(mean),'pointwise_max':str(max(risk)),'saturation_probability':str(sat/M**2),'oracle_reweight_min':str(mn),'oracle_reweight_max':str(mx),'asymmetric_coarse_reweight_min':str(n2),'asymmetric_coarse_reweight_max':str(m2),'reported_mean_charge':'3244/20655','reported_oracle_min':'347/4335'}
print(json.dumps(result,indent=2))
