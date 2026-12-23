"""Independent prime inventory via odd-only Eratosthenes p<=60M and SPF k<=30M/101; not inherited smooth-order or MR code."""
import json
from pathlib import Path
from math import isqrt,gcd
from array import array
Q=[q for q in range(101,200) if all(q%d for d in range(2,isqrt(q)+1))]
C=30_000_000
M=C//101
spf=array('I',[0])*(M+1)
for d in range(2,isqrt(M)+1):
 if spf[d]==0:
  for j in range(d*d,M+1,d):
   if spf[j]==0:spf[j]=d
odd=bytearray(b'\1')*C;odd[0]=0
for d in range(3,isqrt(2*C)+1,2):
 if odd[d//2]:
  a=d*d//2
  odd[a::d]=b'\0'*((len(odd)-a+d-1)//d)
fac=[()]*(M+1)
for k in range(2,M+1):
 p=spf[k] or k
 pf=fac[k//p]
 fac[k]=pf if pf and pf[0]==p else (p,)+pf
# fac sorted ascending.
R=Path('w28audit/bundles/wave27');refs={}
for f in R.glob('w27b0[123]*results.json'):
 for row in json.loads(f.read_text())['rows']:refs[row['q']]=row['stats']
out=[]
for q in Q:
 n_gen=n_adm=n_bad=0; survivors=[]
 for k in range(1,C//q+1):
  fs=fac[k]
  if fs and fs[-1]>q:continue
  e=q*k
  a=0;b=0;h=e
  while h%2==0:h//=2;a+=1
  while h%3==0:h//=3;b+=1
  bs=(1,) if a>=1 and not(a>=3 and b>=1) else ()
  if (a>=2 and b>=1) or a==b==0:bs+=(2,)
  n_gen+=len(bs)
  for i in bs:
   p=i*e+1
   if gcd(p,385)!=1:continue
   n_adm+=1
   if p%2==0 or not odd[p//2] or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r in set(fs)|{q}):
    n_bad+=1
   else:survivors.append((p,e,i))
 row=dict(q=q,n_gen=n_gen,n_adm=n_adm,n_bad=n_bad,n_surv=len(survivors))
 for name in ('n_gen','n_adm','n_bad','n_surv'):
  if row[name]!=refs[q][name]:raise RuntimeError((q,name,row[name],refs[q][name]))
 import hashlib
 row['sha256_survivors']=hashlib.sha256(json.dumps(sorted(survivors),separators=(',',':')).encode()).hexdigest()
 out.append(row)
 print(json.dumps(row),flush=True)
