"""Noncube q=5 charge replacement for the odd-index-two certificate.
Run python3 -B -S verify_stage5.py [PATH_TO_BAN_THREE_LOG].
Without an argument the old head is read as a cited input, not regenerated.
"""
import sys
from hashlib import sha256
from pathlib import Path
if not __debug__: raise RuntimeError("assertions required")
if len(sys.argv)>1:
 log=Path(sys.argv[1]).read_bytes()
 assert sha256(log).hexdigest()=="42c1d3c248499d2a0bdfa3084eecf67edcaffb713c42910c64a8dece85b88146"
 assert any(x.startswith(b"q 5 ") and b"head [1381971486620144,1381971486672195]" in x for x in log.splitlines())
from itertools import product
from math import gcd,isqrt
from fractions import Fraction as F
def prime(p):
 return all(p%r for r in range(2,isqrt(p)+1))
def eligible(e,h):
 p=h*e+1
 return prime(p) and all(pow(g,e,p)==1 for g in (2,3)) and all(any(pow(g,e//r,p)!=1 for g in (2,3)) for r in (2,3,5) if e%r==0)
def masks(p,n,t):
 v={}
 for i,j in product(range(n),repeat=2):
  s=pow(pow(2,i,p)*pow(3,j,p),t,p)
  v[s]=v.get(s,0)|(1<<(i*n+j))
 return v
P=[11,31,41,61,241]
N=24
a,b,c=(masks(p,N,1) for p in (5,7,13))
assert len(a)==4 and len(b)==6 and len(c)==12
assert all(x&y for x,y in product(a.values(),b.values()))
free=~(a[1]|b[1])
rs=[masks(p,N,5) for p in P]
assert list(map(len,rs))==[2,6,8,12,24]
def direction(p,e):
 a,b=(pow(g,e//5,p) for g in (2,3))
 return 5 if a==1 else next(i for i in range(5) if pow(a,i,p)==b)
assert len(set(direction(p,5*len(r)) for p,r in zip(P,rs)))==5
# For each nonempty active set of size n, star bound 1+4n on F_5^2.
# If the origin is omitted each saturated line instead has 4/24 mass.
for n in range(1,6):
 assert max(F(1+4*n,25),F(n,6))<=F(1,5)+F(4,5)*F(n-1,5)
def excess(ls):
 union=total=0
 for line in ls:
  v=line&free
  union|=v
  total+=v.bit_count()
 return total-union.bit_count()
M=max(excess(ls) for ls in product(*[r.values()for r in rs]))
assert M==134
heavy=F(M,5*N*N)
print("heavy",heavy)
oldrows=[]
seen=set()
cap=heavy
def remember(p,e,s):
 v={};d={}
 for r in (2,3,5):
  if e%r:continue
  v[r]=1
  while e%(v[r]*r)==0:v[r]*=r
  x,y=(pow(g,e//r,p) for g in (2,3))
  d[r]=r if x==1 else next(i for i in range(r) if pow(x,i,p)==y)
 assert v[5]==s
 oldrows.append((v,d))
def single(p,e,s):
 # projection to mod24 image has order gcd(24,e/s)
 z=gcd(N,e//s)
 u=masks(p,N,e//z)
 assert len(u)==z
 # only 5,7,13 used: a deeper row could be dependent on 17's lifts
 w=max(max((t&free&~x).bit_count()for x in c.values())for t in u.values())
 return F(w*z,N*N*e)
def show(s,x):print(s,x,float(x))
for h in (1,2):
 # odd-order h=2 impossible since 5^c mod12 is 1 or 5, never 11
 assert all(pow(5,c,12) in (1,5) for c in (1,2))
 raw=F();filtered=F();n=0;tot=F()
 for aa,bb,cc in product(range(16),range(11),range(1,8)):
  if h==1 and (aa<1 or aa>=3 and bb):continue
  if h==2 and (aa<2 or bb<1):continue
  s=5**cc;e=2**aa*3**bb*s
  if e>50000:continue
  tot+=F(1,e)
  if not eligible(e,h):continue
  n+=1;p=h*e+1
  if h==1:remember(p,e,s)
  if p in P:
   assert e==5*len(rs[P.index(p)])
   seen.add(p);continue
  raw+=F(1,e);filtered+=single(p,e,s)
 # full all a>=1 gives 3/2; excluded a>=3,b>=1 gives 1/8
 tail=(F(11,8) if h==1 else F(1,4))*F(1,4)-tot
 print('h',h,'rows',n)
 show('remaining nominal',raw);show('filtered *5/4',filtered*F(5,4));show('tail *5/4',tail*F(5,4))
 assert n==(28 if h==1 else 19)
 cap+=F(5,4)*(filtered+tail)
 if h==2: show('index-two 5-stage nominal incl tail',raw+tail+F(1,120))
assert seen==set(P) and cap==F(26531630039,298598400000)
show('replacement',cap)
J=U=H=V=raw=F()
assert len(oldrows)==28
for (v,d),(w,f) in product(oldrows,repeat=2):
    z=F(25,16*v[5]*w[5])
    for r in (2,3):
        a,b=v.get(r,1),w.get(r,1)
        den=a*b if r in d and r in f and d[r]!=f[r] else max(a,b)
        z/=den
    raw+=z
    dirs={d.get(2),f.get(2)}-{None}; sl={d.get(3),f.get(3)}-{None}
    if len(dirs)>1:continue
    if not dirs:V+=z
    elif max(v.get(2,1),w.get(2,1))==2 and not sl:
        assert dirs=={0}
        J+=z
    elif 1 not in dirs:U+=z/4
    elif 2 not in sl and len(sl)<=1:H+=z/6
old=F(201696613694864069,202500000000000000)
head=F(1381971486672195,10**16)
give_back=(J+V)*F(11080,20736)+U+H
updated=old-head+give_back+cap
for name,x in dict(J=J,U=U,H=H,V=V,raw=raw,give_back=give_back,net=head-give_back,updated=updated).items():show(name,x)
assert raw<head and give_back==F(413004519942619,12093235200000000)
assert updated==F(4633414898695690195567,4723920000000000000000)<1
