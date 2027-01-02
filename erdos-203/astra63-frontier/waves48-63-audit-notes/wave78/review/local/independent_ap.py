from itertools import product
from math import gcd
import json
rows=[]
for k in range(1,5):
 A=B=set(range(-5,6)); C=set(range(-(9-k),10-k)); D=set(range(-k,k+1))
 # since |x+y|+|x-y|<=10, if x-y outside D, then |x+y|<=9-k.
 if not all(abs(a+b)+abs(a-b)==2*max(abs(a),abs(b)) for a,b in product(A,B)): raise ValueError("identity")
 for modulus in (19,19**2,19**3,23**2,31**3):
  for d,u,v in ((1,0,0),(2,7,11),(modulus-1,3,5)):
   if gcd(d,modulus)!=1: raise ValueError("unit")
   X={ (d*x+u)%modulus for x in A}; Y={(d*y+v)%modulus for y in B}
   U={(d*c+u+v)%modulus for c in C}; V={(d*z+u-v)%modulus for z in D}
   uncovered=sum((a+b)%modulus not in U and (a-b)%modulus not in V for a,b in product(X,Y))
   if uncovered!=0 or [len(S) for S in (X,Y,U,V)]!=[11,11,len(C),len(D)]: raise ValueError("coverage")
 # Explicit failure of naive same-representative lift at a different slope -1+q.
 q=19;q2=q*q
 X,Y,U,V=({x%q2 for x in S} for S in (A,B,C,D))
 rows.append({'k':k,'tests_exact_slope_minus1':15,'different_slope_same_sets_uncovered':sum((a+b)%q2 not in U and (a+(q-1)*b)%q2 not in V for a,b in product(X,Y))})
print(json.dumps(rows))
