"""Validate source witnesses against independently recovered projections."""
import json
from pathlib import Path
from itertools import product
p=Path(__file__).parent
cases=[list(map(int,x.split())) for x in (p/'orbit_inputs.txt').read_text().splitlines()]
out=json.loads((p/'t04.json').read_text())['q17_q19_orbits']['unresolved']
for c,x in zip(cases,out,strict=True):
 q,m,K,na,nb,*z=c
 a,b=z[:na],z[na:];A=x['A_lift'];B=x['B_lift'];C=set(x['output_lift']);Q=q*q
 if x['best_circular_family']!='C' or x['slope']!=m or len(C)!=K:raise ValueError(x)
 if sorted(y%q for y in A)!=a or sorted(y%q for y in B)!=b:raise ValueError('projection')
 if not all((u+v)%Q in C for u,v in product(A,B)):raise ValueError('witness membership')
 print('PASS',q,'K',K,'pairs',na*nb)
