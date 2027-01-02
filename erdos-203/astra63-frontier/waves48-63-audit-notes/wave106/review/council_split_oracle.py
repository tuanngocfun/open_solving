from math import comb
import json
def mul(a,b,p):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]=(r[i+j]+x*y)%p
 return r
def det(M,p):
 if len(M)==1:return M[0][0]%p
 return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in M[1:]],p) for j,x in enumerate(M[0]))%p
def verify(c,p,branch):
 e=-8*pow(3,2*c-1,p)%p
 A=[x for x in range(p) if (x**3-(x if branch==0 else 1))%p==0]
 if len(A)!=3:raise ValueError('normalization')
 n=2*c-1
 # direct reciprocal by multiplying finite geometric series for actual A
 ha=[1]
 for x in A:ha=mul(ha,[pow(x,j,p) for j in range(n+1)],p)[:n+1]
 def U(a,b,s):
  if min(a,b,s)<0:return 0
  return sum(comb(a,k)*comb(b,s-k)*pow(e,s-k,p) for k in range(max(0,s-b),min(a,s)+1))%p
 if U(c,c,2)!=0:raise ValueError('not candidate')
 m1=[[U(c-1,c,s),U(c,c-1,s)] for s in (1,2)]
 if not det(m1,p):raise ValueError('centering')
 B=[1,0];C=[1,0];D=[1,0]
 for w in range(2,n+1):
  rhs=[]
  for s in (0,1,2):
   value=0
   for j,b in enumerate(B):
    for l,cl in enumerate(C):
     for h,dh in enumerate(D):
      i=w-j-l-h
      if i>=0:value+=ha[i]*b*cl*dh*U(c-l,c-h,s+i)
   rhs.append(-value%p)
  if w<=c:
   M=[[U(c,c,s),U(c-w,c,s),U(c,c-w,s)] for s in (0,1,2)]
   d=det(M,p)
   if not d:raise ValueError('singular')
   z=[det([[rhs[i] if k==j else M[i][k] for k in range(3)] for i in range(3)],p)*pow(d,-1,p)%p for j in range(3)]
   B.append(z[0]);C.append(z[1]);D.append(z[2])
  else:
   B.append(rhs[0])
   if any(rhs[s]!=B[-1]*U(c,c,s)%p for s in (1,2)):
    return dict(c=c,p=p,branch=branch,obstruction=w)
 inv=[1]
 for k in range(1,n+1):
  inv.append(-sum(B[j]*inv[k-j] for j in range(1,k+1))%p)
 def roots(poly):
  found=[]
  for x in range(p):
   v=0
   for a in poly:v=(v*x+a)%p
   if not v:found.append(x)
  return found
 r=[roots(poly) for poly in (inv,C,D)]
 if all(len(x)==k for x,k in zip(r,[n,c,c])):raise ValueError('unexcluded')
 return dict(c=c,p=p,e=e,branch=branch,roots_A=A,roots_BCD=r,counts=[len(x) for x in r],required=[n,c,c])
rows=[verify(c,p,branch) for c,p,branch in [(5,131,0),(5,601,0),(9,19,1),(13,31,0),(13,47,0),(13,89,0),(13,281,0),(13,1459,0),(20,61,0)]]
print(json.dumps(rows,sort_keys=True,indent=2))
