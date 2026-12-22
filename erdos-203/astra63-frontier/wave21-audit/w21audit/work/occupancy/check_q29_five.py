"""Exact finite genuine-row test, local stage only; no global cover claim."""
from math import lcm,isqrt
from fractions import Fraction as F
from collections import Counter
q=29;P=[59,233,349,523,929];A=[5,7,13,17,19,37,73,97]
eta=F(2257,5184);delta=F(3,20)
def need(x,msg):
 if not x:raise ValueError(msg)
def joint_order(p):
 return next(e for e in range(1,p) if pow(2,e,p)==pow(3,e,p)==1)
ds=[(p-1)//q for p in P];M=lcm(*ds,144)
for p in P: need(all(p%i for i in range(2,isqrt(p)+1)) and joint_order(p)==p-1,'physical prime/order')
need(all(144%joint_order(p)==0 for p in A),'anchor order')
directions=[]
for p,d in zip(P,ds):
 v=pow(2,d,p);w=pow(3,d,p)
 directions.append(next((a for a in range(q) if v!=1 and pow(v,a,p)==w),q))
need(len(set(directions))==len(P),'distinct q directions')
def tables(P,b):
 return [(p,[pow(2,b*t,p) for t in range(M)],[pow(3,b*t,p) for t in range(M)]) for p in P]
Ap=tables(A,1);Pp=tables(P,q)
hist=Counter();total=0;full_intersection=0
for k in range(M):
 for l in range(M):
  n=sum(a[k]*b[l]%p==1 for p,a,b in Pp)
  full_intersection+=n==len(P)
  if any(a[k]*b[l]%p==p-1 for p,a,b in Ap):continue
  total+=1
  hist[n]+=1
need(total==38700 and [hist[k] for k in range(6)]==[15296,20848,1644,648,246,18],'fixed-offset histogram')
need(F(total,M*M)>=eta,'survivors eta')
need(full_intersection==24,'homogeneous intersection count')
def alpha(n):return F(n*(q-1)+1,q*q) if n else F(0)
ys=[(F(cnt,total),alpha(n)) for n,cnt in sorted(hist.items())]
mu=sum(w*x for w,x in ys);v=sum(w*x*x for w,x in ys);z=sum(w*x*x*x for w,x in ys)
optm=min(mu,v/(2*delta));scarf=(optm-delta*optm**2/v)/(1-delta)
cubic=F(4,27)/delta**2*z/(1-delta)
exact=sum(w*max(0,(x-delta)/(1-delta)) for w,x in ys)
# Any five distinct-direction affine q-lines have union <= Hunter 5q-4.
# Four or fewer have density <=4/q<delta.
# Prior five-fold intersection any offsets is empty or a translate of
# homogeneous intersection; survivor denominator >=eta.
unif=F(full_intersection,M*M)/eta*max(0,(alpha(5)-delta)/(1-delta))
need(exact<=unif and unif==F(891,64536658),'uniform cap')
for label,t in [('mu',mu),('M2',v),('M3',z),('M3/M2',z/v),('threshold',v/optm),('fixed_offset_charge',exact),('Scarf',scarf),('cubic',cubic),('all_offset_cap',unif)]:
 print(label,t,float(t))
print('PASS q29 finite five rows; all-offset only under fixed uniform B0b base law')
