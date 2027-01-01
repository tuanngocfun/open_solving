"""Independent finite-field root-count audit; no factorization routines in arithmetic oracle."""
import json,pathlib,sys
from collections import Counter
import sympy as sp
ROOT=pathlib.Path(__file__).resolve().parent
def trim(a):
 while a and a[-1]==0:a.pop()
 return a
def divmod_poly(a,b,q):
 a=a[:]; quot=[0]*max(0,len(a)-len(b)+1)
 inv=pow(b[-1],-1,q)
 while a and len(a)>=len(b):
  off=len(a)-len(b); c=a[-1]*inv%q; quot[off]=c
  for j,x in enumerate(b):a[j+off]=(a[j+off]-x*c)%q
  trim(a)
 return trim(quot),a
def mulmod(a,b,m,q):
 if not a or not b:return []
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%q
 return divmod_poly(trim(c),m,q)[1]
def xpow(n,m,q):
 b=divmod_poly([0,1],m,q)[1]; a=divmod_poly([1],m,q)[1]
 while n:
  if n&1:a=mulmod(a,b,m,q)
  n>>=1
  if n:b=mulmod(b,b,m,q)
 return a
def gcd(a,b,q):
 while b:a,b=b,divmod_poly(a,b,q)[1]
 return a
def ev(a,t,q):
 z=0
 for x in reversed(a):z=(z*t+x)%q
 return z
def count(a,q):
 a=trim([x%q for x in a])
 if not a:return max(0,q-3)
 if len(a)==1 or q<=3:return 0
 p=xpow(q,a,q)
 if len(p)<2:p += [0]*(2-len(p))
 p[1]=(p[1]-1)%q
 g=gcd(a,trim(p),q)
 return len(g)-1-sum(ev(a,t,q)==0 for t in [0,1,q-1])
def main():
 rows=json.loads((ROOT/'all48.json').read_text())['rows']
 data=json.loads((ROOT.parents[1]/'src/w104_h3_pinned_support_48.json').read_text())
 sy=sp.Symbol('m')
 counts=Counter(); all_bad=set(); summary=[]
 for row in rows:
  n=row['row_index']; expr=sp.Poly(row['fp_expr'],sy)
  coeff=list(map(int,reversed(expr.all_coeffs())))
  ps=row['bad_primes']; pinned=list(map(int,data['rows'][str(n)]['bad_primes']))
  if ps != pinned:raise RuntimeError(('support mismatch',n,ps,pinned))
  nroots=0
  for q in ps:
   all_bad.add(q); counts['incidences']+=1
   k=count(coeff,q); nroots+=k; counts['roots']+=k
   if q<1000:
    brute=sum(ev(coeff,t,q)==0 for t in range(2,q-1))
    if k!=brute:raise RuntimeError((n,q,k,brute))
    counts['brute_incidence']+=1
   for live in row['live_branches']:
    if live['q']==q:
     if not (2<=live['m']<q-1 and ev(coeff,live['m'],q)==0):raise RuntimeError(('bad_live_root',n,q,live))
     counts['live_roots']+=1
  if nroots!=row['roots_tested']:raise RuntimeError(('root count mismatch',n,nroots,row['roots_tested']))
  summary.append([n,nroots,len(ps)])
 counts['distinct_primes']=len(all_bad); counts['rows']=len(rows)
 print(json.dumps({'summary':counts,'rows':summary},indent=2))
if __name__=='__main__':main()
