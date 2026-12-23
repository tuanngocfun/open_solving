import ast,re,math
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
src=Path('w29audit/out/paircap/genuine_saturation.log').read_text()
pat=r'^r (\d+) k (\d+) alpha (\d+/\d+) D (\d+/\d+) current (\[.*?\]) later (\[.*?\]) m (\d+) M (\d+)$'
count=0
for ln in src.splitlines():
 z=re.match(pat,ln)
 if not z: continue
 r,k,alpha,D,cs,ls,m,M=z.groups(); r,k,m,M=map(int,(r,k,m,M)); cs=ast.literal_eval(cs);ls=ast.literal_eval(ls)
 primes=[t[0] for t in cs]+[t[0] for t in ls]; anchors=[5,7,13,17,19,37,73,97]
 if len(set(primes+anchors))!=len(primes)+len(anchors):raise RuntimeError('duplicate')
 if M!=math.prod(primes+anchors):raise RuntimeError('CRT modulus')
 for p,e,*_ in cs+ls:
  if not sp.isprime(p) or (p-1)%e or (p-1)//e not in (1,2):raise RuntimeError('bad p')
  if math.lcm(int(sp.n_order(2,p)),int(sp.n_order(3,p)))!=e:raise RuntimeError('bad e')
  if e%r or e%(r*r)==0:raise RuntimeError('v_r')
 # One COMMON exponent lift modulo every row (not per-row).
 L=math.lcm(*(e//r for p,e,*_ in cs+ls),*(int(sp.ilcm(sp.n_order(2,p),sp.n_order(3,p))) for p in anchors))
 if L%r==0:raise RuntimeError('lift nonunit')
 s=L*pow(L,-1,r)
 B=set(); A=set()
 for x in range(r):
  for y in range(r):
   if any((pow(2,s*x,p)*pow(3,s*y,p)*m+1)%p==0 for p,e,*_ in cs):B.add((x,y))
   if all((pow(2,s*x,p)*pow(3,s*y,p)*m+1)%p==0 for p,e,*_ in ls):A.add((x,y))
   if any((pow(2,s*x,p)*pow(3,s*y,p)*m+1)%p==0 for p in anchors):raise RuntimeError('anchor hit')
 if A!={(0,0)} or A&B or F(len(B),r*r)!=F(alpha) or F(alpha)<F(3,20):raise RuntimeError('bad fibre')
 count+=1
print('independent common lift and full direct modular hit enumeration',count,'/11 PASS')
if count!=11:raise RuntimeError('count')
