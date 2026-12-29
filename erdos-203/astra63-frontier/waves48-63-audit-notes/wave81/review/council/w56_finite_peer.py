"""Independent exact finite W4-W6 feasibility via direct binomial and row quotients."""
from math import comb
from itertools import product
from collections import Counter
import json,sys
def bn(n,k):return comb(n,k) if 0<=k<=n else 0
def co(sh,w,i,m,q,u):
 a,b,c,d=sh;A=a-1-w+i+u[0];B=b-1-i+u[1];C=c-u[2];D=d-u[3]
 if min(A,B,C,D)<0 or A+B!=C+D:return 0
 return sum(bn(C,B-j)*bn(D,j)*pow(m,j,q) for j in range(D+1))%q
def unit(j,k):return [k if i==j else 0 for i in range(4)]
def columns(sh,w,m,q):return [[co(sh,w,t,m,q,unit(j,w)) for j in range(4)] for t in range(w+1)]
def solve(A,b,q):
 rows=[[x%q for x in r]+[y%q] for r,y in zip(A,b)];n=len(A[0]);i=0; piv=[]
 for j in range(n):
  k=next((k for k in range(i,len(rows)) if rows[k][j]),None)
  if k is None:continue
  rows[i],rows[k]=rows[k],rows[i]; v=pow(rows[i][j],-1,q);rows[i]=[(x*v)%q for x in rows[i]]
  for k in range(len(rows)):
   if k!=i:
    v=rows[k][j];rows[k]=[(x-v*y)%q for x,y in zip(rows[k],rows[i])]
  piv.append(j);i+=1
 return i,rows,piv,tuple(r[-1] for r in rows[i:])
def ker(A,q):
 r,R,piv,_=solve(A,[0]*len(A),q);n=len(A[0]);fs=[j for j in range(n) if j not in piv]
 if len(fs)!=1:return r,None
 v=[0]*n;v[fs[0]]=1
 for i,j in enumerate(piv):v[j]=-R[i][fs[0]]%q
 return r,v
def tail(P,w,q):
 E=[1]
 for j in range(1,w):E.append(-sum(P[i]*E[j-i] for i in range(1,j+1))%q)
 return -sum(P[i]*E[w-i] for i in range(1,w))%q
def check(sh,q,m):
 M2=columns(sh,2,m,q);r,h2=ker(M2,q)
 if r!=3:return 'rankdrop'
 H=[[1,0,x,0,0,0,0] for x in h2]
 def act(w):return [j for j in range(4) if sh[j]>=w]
 def mat(w):return [[r[j] for j in act(w)] for r in columns(sh,w,m,q)]
 def b(w):
  out=[]
  for i in range(w+1):
   z=0
   for u in product(range(w),repeat=4):
    if sum(u)!=w:continue
    term=1
    for j in range(4):term=term*H[j][u[j]]%q
    z+=term*co(sh,w,i,m,q,u)
   if sh[0]<w:z+=tail(H[0],w,q)*co(sh,w,i,m,q,unit(0,w))
   out.append(-z%q)
  return out
 M3=mat(3);r,h3=ker(M3,q);n=len(act(3))
 if r<n-1:return 'relaxed_h3'
 b4=b(4);A4=mat(4)
 if any(solve(A4,b4,q)[3]):return 'w4bad'
 if sh[0]<4:H[0][4]=tail(H[0],4,q)
 b6=b(6);A6=mat(6)
 # W4 fixes a coset of h4; W6 is affine in h4. Joint row system, no arbitrary choice.
 effects=[]
 for j in act(4):
  H[j][4]=1;effects.append([(x-y)%q for x,y in zip(b6,b(6))]);H[j][4]=0
 J=[r+[0]*len(act(6)) for r in A4]+[list(a)+r for a,r in zip(zip(*effects),A6)]
 u=solve(J,b4+b6,q)[3]
 if not any(u):return 'remain'
 if h3 is None:return 'eliminate'
 for j,x in zip(act(3),h3):H[j][3]=x
 if any(solve(mat(5),b(5),q)[3]):return 'eliminate'
 v=solve(J,b4+b(6),q)[3];d=[(y-x)%q for x,y in zip(u,v)]
 pivot=next((j for j,x in enumerate(d) if x),None)
 if pivot is None:return 'eliminate'
 z=-u[pivot]*pow(d[pivot],-1,q)%q
 return 'remain' if z and not any((x+z*y)%q for x,y in zip(u,d)) else 'eliminate'
p=json.load(open(sys.argv[1]));out=[]
for x in p['consistent_exceptions']:
 sh=tuple(x['shape']);q=int(x['q']);m=int(x['m0']);out.append({'shape':sh,'q':str(q),'m':str(m),'result':check(sh,q,m)})
keys={(tuple(x['shape']),x['q'],x['m']) for x in out}
print(json.dumps({'counts':dict(Counter(x['result'] for x in out)),'large':dict(Counter(x['result'] for x in out if int(x['q'])>307)),'unique':len(keys),'rows':out},indent=2))
