#!/usr/bin/env python3
"""Independent candidate census and small-prime root/projective checks.
Usage: python -BO independent_h3.py /path/to/package
"""
import sys,json,math,itertools,importlib.util,random
from pathlib import Path
import sympy as s
base=Path(sys.argv[1]); spec=importlib.util.spec_from_file_location('w103',base/'w103_h3_all48_repaired_engine.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
ledger=json.loads((base/'w103_h3_all48_ledger.json').read_text())
m=s.Symbol('m')
def ck(u,v,c,d):
 if min(u,v,c,d)<0 or u+v!=c+d:return 0
 return sum(math.comb(c,v-j)*math.comb(d,j)*m**j for j in range(max(0,v-c),min(d,v)+1))
# use sympy matrix determinants, monic factors; no import functions from stock for census.
rows=[]
for a in range(3,12):
 b=11
 for d in range(2,(a+b-2)//2+1):
  c=a+b-2-d
  z=s.Poly(ck(a-1,b-1,c,d),m)
  K={f.monic().as_expr() for f,e in s.factor_list(z)[1]}
  M=[]
  for t in range(4):
   i,j=a-4+t,b-1-t
   M.append([ck(i+3,j,c,d),ck(i,j+3,c,d),ck(i,j,c-3,d),ck(i,j,c,d-3)])
  X=s.Matrix(M)[:, [0,1,2]+([3] if d>=3 else [])]
  polys=[s.Poly(X.extract(sel,range(X.cols)).det(method='domain-ge'),m) for sel in itertools.combinations(range(4),X.cols)]
  g=s.Poly(s.gcd_list([p.as_expr() for p in polys]),m)
  if not g.is_zero and g.degree()>0:
   for f,e in s.factor_list(g)[1]:
    if f.degree()==1 and any(f.eval(t)==0 for t in (-1,0,1)):continue
    if f.monic().as_expr() not in K:rows.append(((a,b,c,d),str(f.monic().as_expr()),e))
canonical=[(tuple(r['tuple']),str(s.Poly(s.sympify(r['fp_expr']),m).monic().as_expr()),r['exp']) for r in ledger['rows']]
if set(rows)!=set(canonical) or len(rows)!=48:raise RuntimeError('census mismatch')
# small q root completeness and all reported live residues.
small=0;smallroots=0;all_live=0;large=[]
for r in ledger['rows']:
 f=s.Poly(s.sympify(r['fp_expr']),m)
 coeff=[int(v) for v in f.all_coeffs()]
 def ev(t,q):
  a=0
  for v in coeff:a=(a*t+v)%q
  return a
 for q in r['bad_primes']:
  if q>=2**64:large.append((r['row_index'],q))
  if q>1000:continue
  oracle=[t for t in range(2,q-1) if ev(t,q)==0]
  if w.roots_mod_p(f,q)!=oracle:raise RuntimeError(f'root mismatch row={r["row_index"]} q={q}')
  small+=1;smallroots+=len(oracle)
 for x in r['live_branches']:
  if x['m'] in (0,1,x['q']-1) or ev(x['m'],x['q'])!=0:raise RuntimeError('bad live root')
  all_live+=1
# direct four-factor product using coefficient dictionary with total homogeneous weight.
def mul(A,B,q):
 Z={}
 for (x,y),u in A.items():
  for (i,j),v in B.items():
   k=(x+i,y+j);Z[k]=(Z.get(k,0)+u*v)%q
 return Z
def oracle(wt,a,b,c,d,m,q,vecs):
 factors=[]
 for k,n in enumerate((a,b,c,d)):
  n=11 if k<2 else n # padding first two gives common coordinate shift.
  F={}
  for d0,v in vecs.items():
   if d0>=wt or n<d0:continue
   t=n-d0;x=v[k]%q
   if k==0:P={(t,0):x}
   elif k==1:P={(0,t):x}
   else:P={(t-j,j):x*math.comb(t,j)*pow(1 if k==2 else m,j,q)%q for j in range(t+1)}
   for ind,u in P.items():F[ind]=(F.get(ind,0)+u)%q
  factors.append(F)
 P={(0,0):1}
 for F in factors:P=mul(P,F,q)
 return [(-P.get((a-1-wt+t+11,b-1-t+11),0))%q for t in range(wt+1)]
rng=random.Random(103);checks=0
for row in ledger['rows']:
 a,b,c,d=row['tuple']
 for q in [5,7,11,13,17,19,23,29,31]:
  for k in range(5):
   t=rng.randrange(q);v2,v3,v4=([rng.randrange(q) for _ in range(4)] for j in range(3))
   vs={0:[1]*4,2:v2,3:v3,4:v4}
   for wt,got in [(4,w.rhs4_fq(v2,a,b,c,d,t,q)),(5,w.rhs5_fq(v2,v3,a,b,c,d,t,q)),(6,w.rhs6_fq(v2,v3,v4,a,b,c,d,t,q))]:
    if got!=oracle(wt,a,b,c,d,t,q,vs):raise RuntimeError(f'RHS mismatch {row["row_index"]} {q} {wt}')
    checks+=1
print(json.dumps({'census_matches':48,'small_prime_row_pairs':small,'small_roots':smallroots,'live_roots_verified':all_live,'rhs_checks':checks,'large_prime_occurrences':len(large),'largest_digits':max(len(str(p)) for _,p in large)},indent=2))
