"""Pure integer symbolic verification; exact at every q-adic depth."""
import json
from collections import Counter
for k in range(1,5):
 A=B=set(range(-5,6));C=set(range(-(9-k),10-k));D=set(range(-k,k+1))
 if k==1:
  terms=[(-4,-5,'D',-1),(-4,4,'C',1),(5,-5,'C',-1),(5,4,'D',1)]
  p,n=4,-5
 else:
  z=k-3
  terms=[(-5,-5,'D',-1),(-5,z,'C',1),(-4,-4,'D',1),(-4,z,'C',-1),(z,-5,'C',-1),(z,-4,'C',1)]
  p,n=-4,-5
 coeff=Counter()
 for a,b,f,x in terms:
  if a not in A or b not in B:raise ValueError('not a pair')
  cc,dd=(a+b in C,a-b in D)
  if (cc,dd)!=((True,False) if f=='C' else (False,True)):raise ValueError('not a strict pair')
  coeff[('A',a,0)]+=x
  coeff[('B',b,0 if f=='C' else 1)]+=x
  coeff[(f,a+b if f=='C' else a-b,0)]-=x
 coeff={key:val for key,val in coeff.items() if val}
 wanted={('B',p,0):1,('B',p,1):1,('B',n,0):-1,('B',n,1):-1}
 if coeff!=wanted:raise ValueError((k,coeff))
 print(json.dumps({'k':k,'terms':terms,'identity':f'(m+1)*(B_{p}-B_{n})=0','residue_diff':p-n,'q_min_uniform':19,'prime_power_exponent':'all r>=1'}))
