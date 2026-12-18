#!/usr/bin/env python3
"""Exact whole-stage q=11 replacement and new noncube multiplicity ranks.

Usage: python3 -B -S check_stage11.py PATH/TO/stage7-addendum/replay
"""
import sys
import re
from pathlib import Path
from itertools import product
from math import isqrt,prod
from fractions import Fraction as F
from hashlib import sha256
from runpy import run_path

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
root=Path(sys.argv[1]).resolve()
prev=run_path(str(Path(__file__).with_name("check_noncube_multiplicity.py")))
old=prev["old"]
check=prev["check"]
sys.path.insert(0,str(root/"q11-499-local-pilot"))
sys.argv[1]=str(root/"baseline")
from q7_whole_finite import exact,density_5
def ppowers(r,D):
 m=1
 while m<=D:
  yield m
  m*=r
def shapes(D):
 for a,b,c,d,f in product(*(list(ppowers(r,D)) for r in (2,3,5,7,11))):
  e=a*b*c*d*f
  if f==1 or e>D:continue
  if a>=2 and (a<8 or b==1): yield (1,e,a,b,c,d,f)
  if a>=4 and b>=3: yield (2,e,a,b,c,d,f)
  if a==b==1 and c*d*f%12==11: yield (2,e,a,b,c,d,f)
def dr(p,e,q,m):
 x,y=pow(2,e//m,p),pow(3,e//m,p)
 swap=pow(x,m//q,p)==1
 if swap:x,y=y,x
 if pow(x,m//q,p)==1:raise ValueError('profile')
 N=isqrt(m)+1; z=1; tab={}
 for i in range(N):
  tab[z]=i
  z=z*x%p
 step=pow(z,-1,p)
 for j in range(N):
  if y in tab: return m,(j*N+tab[y])%m,swap
  y=y*step%p
 raise ValueError('log')
def prime(n):
 if n%2==0:return n==2
 return n>1 and all(n%d for d in range(3,isqrt(n)+1,2))
raw=F(11,8)*F(5,4)*F(7,6)*F(1,10)+F(1,4)*F(5,4)*F(7,6)*F(1,10)+F(25,24)*F(49,48)*F(11,120)+F(5,24)*F(7,48)*F(1,120)
reserve=prev["reserve"]
log=root/"baseline/ban-three.log"
check(sha256(log.read_bytes()).hexdigest()=="42c1d3c248499d2a0bdfa3084eecf67edcaffb713c42910c64a8dece85b88146",
      "stage ledger hash")
def endpoint(q):
    line=next(s for s in log.read_text().splitlines() if s.startswith(f"q {q} "))
    records={label:(int(lo),int(hi)) for label,lo,hi in
             re.findall(r"(known|cross|both|head) \[([0-9]+),([0-9]+)\]",line)}
    check(len(records)==4 and all(records["head"][i]==sum(records[k][i] for k in
          ("known","cross","both")) for i in (0,1)), "cumulative endpoints")
    return records["head"][1]
head=F(endpoint(11)-endpoint(7),10**16)
check(head==F(235986256051173,10**16), "isolated old stage 11")
delta=F(19,100); eta=1/(4*delta*(1-delta)); L={5:F(5,4),7:F(100,81)}
d23=old.direction(dr(23,11,11,11),11)
def init(D):
 residual=raw
 R=[]; seen=set()
 for i,e,a,b,c,d,f in shapes(D):
  assert (i,e) not in seen
  seen.add((i,e));residual-=F(1,e)
  p=i*e+1
  if p==23 or not prime(p) or any(pow(j,e,p)!=1 for j in (2,3)):continue
  if any(all(pow(j,e//r,p)==1 for j in (2,3)) for r,s in zip((2,3,5,7,11),(a,b,c,d,f)) if s>1):continue
  forms={r:dr(p,e,r,m if r!=11 else 11) for r,m in zip((2,3,5,7,11),(a,b,c,d,f)) if m>1}
  R.append((p,e,forms,i==2 and a>1,f))
 return R,residual,len(seen)
def giveback(R):
 J=U=H=V=F()
 R=[(A,f) for p,e,A,extra,f in R if not extra and e<=50000]
 for (A,f),(B,g) in product(R,repeat=2):
  k=set(A)|set(B)
  z=eta*F(11,10)**2/(f*g)
  for r in (2,3,5,7):
   ts=old.reduce_forms(A,B,r)
   z/=prod(m for m,_,_ in ts)
   if ts and r in L:z*=L[r]
  if 7 in k: z*=F(7,6) if 5 in k else F(25,24)
  dirs={old.direction(M[2],2) for M in (A,B) if 2 in M}
  sl={old.direction(M[3],3) for M in (A,B) if 3 in M}
  if len(dirs)>1:continue
  if not dirs:V+=z
  elif max(M.get(2,(1,))[0] for M in (A,B))==2 and 3 not in k:
   assert dirs=={0};J+=z
  elif 1 not in dirs:U+=z/4
  elif 2 not in sl and len(sl)<=1:H+=z/6
 return F(11080,20736)*(J+V)+U+H,len(R)

def getT(r,T):
 return tuple((min(n,m),a%min(n,m),s) for m,a,s in T for n in (16 if r==2 else 9,))
def charge(R):
 total=finold=finnew=F(0)
 for (p,e,A,I,f),(u,f0,B,J,g) in product(R,repeat=2):
  T,U,V,W=(exact(r,A,B) for r in (2,3,5,7))
  f0=eta*old.retained(getT(2,T),getT(3,U))/ (f*g*prod(m for m,_,_ in T+U+V+W))
  f0*=F(11,10)**sum(old.direction(D[11],11)==d23 for D in (A,B))
  if V:
   f0*=L[5]
   if len(V)==2 and len(old.reduce_forms(A,B,5))==1:f0*=F(25,24)
  if W:
   f0*=L[7]
   h7=F(49,48) if len(W)==2 and len(old.reduce_forms(A,B,7))==1 else F(1)
   g7=F(1) if len(W)==1 and old.direction(W[0],7)!=2 else F(7,6)
   assert h7<=g7
   f0*=h7+(g7-h7)*density_5(V)
  total+=f0
  if not (I or J):finold+=f0
  else:finnew+=f0
 return total,finold,finnew


D=4_000_000
R,res,raw_count=init(D)
K,glen=giveback(R)
check(len(R)==321 and glen==50 and res>0, "stage 11 census")
check(K==F(250405710080944428713,61826666101063253913600), "give-back")
tail=res*F(5,4)*F(100,81)*F(7,6)*F(11,10)*F(100,81)
A,B,C=charge(R)
check(A==B+C==F(3634288658377531981701475107703357490953511,
               198768067967353249389973489202850693120000000), "finite pair sum")
check(tail==F(127677461775521576307181,309263491907634297470976000), "stage tail")
spare=reserve+head-K-A-tail
check(spare==F(135364881594206682638668616668650816575181910607,
               20432572776249306063936419531543040000000000000000), "stage 11 reserve")

# Retain only outsiders with a factor at least 13.  The same analytic
# rank guard applies to every subset of the prior outside candidates.
rank=[(w,p) for w,p in prev["rank"] if max(old.factors((p-1)//2))>=13]
restricted=[(w,p) for w,p in rank if p not in (313,409,457)]
check(rank[0]==(F(25,4536),313), "largest outsider")
check([p for _,p in restricted[:4]]==[1129,1033,1249,1489], "four outside ranks")
threshold=restricted[3][0]
check(12**4*(prev["N"]+1)**3*threshold**4>1, "unseen rank envelope")
a=rank[0][0]
b=sum(w for w,_ in restricted[:4])
check(a<spare and b==F(248340835,39406977792)<spare, "strict exclusion")
print("stage-11 raw/genuine rows",raw_count,len(R))
print("old additive charge and restored deductions",head,K)
print("stage-11 finite charge and tail",A,tail)
print("stage-11 reserve",spare)
print("largest eligible outsider",rank[0])
print("four highest after excluding 313,409,457",restricted[:4])
print("slack with at most 1 outsider",spare-a)
print("slack with at most 4 outsiders after excluding 313,409,457",spare-b)
