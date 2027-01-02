from math import comb,isqrt
from functools import lru_cache
from collections import Counter
import json
ps=[p for p in range(5,10001) if all(p%k for k in range(2,isqrt(p)+1))]
def check(c,d,p,e,x,y):
 @lru_cache(None)
 def U(a,b,s):
  if min(a,b,s)<0:return 0
  return sum(comb(a,s-j)*comb(b,j)*pow(e,j,p) for j in range(max(0,s-a),min(s,b)+1))%p
 # A centered, h2=x, h3=y. Check necessary rows (not sufficient).
 A=[1,0]
 S=[A,[1,0],[1,0],[1,0]]
 for w in range(2,min(c+d,6)+1):
  A.append((x*A[w-2]+(y*A[w-3] if w>=3 else 0))%p)
  act=[1]+([2] if w<=c else [])+([3] if w<=d else [])
  rows=range(2-w,3)
  mat=[]
  for s in rows:
   total=0
   for i in range(w+1):
    for j in range(w-i+1):
     for l in range(w-i-j+1):
      h=w-i-j-l
      if j>=w or l>=w or h>=w:continue
      total+=A[i]*S[1][j]*S[2][l]*S[3][h]*U(c-l,d-h,s+i)
   vals=[U(c,d,s),U(c-w,d,s),U(c,d-w,s)]
   mat.append([vals[a-1] for a in act]+[-total%p])
  n=len(act)
  for k in range(n):
   pivot=next((j for j in range(k,len(mat)) if mat[j][k]),None)
   if pivot is None:return 'SINGULAR',w
   mat[k],mat[pivot]=mat[pivot],mat[k]
   t=pow(mat[k][k],-1,p);mat[k]=[(v*t)%p for v in mat[k]]
   for j in range(len(mat)):
    if j!=k:
     t=mat[j][k];mat[j]=[(a-t*b)%p for a,b in zip(mat[j],mat[k])]
  if any(r[-1] for r in mat[n:]):return 'EXCLUDED', w
  for a in (1,2,3):S[a].append(mat[act.index(a)][-1] if a in act else 0)
 return 'NOT_EXCLUDED', min(c+d,6)
out=[]
for c in range(2,42):
 for d in range(2,42):
  if c==d:continue
  for p in ps:
   if p<=c+d:continue
   e=(-8*pow(3,c+d-1,p))%p
   if e in (0,1,p-1) or (comb(c,2)+c*d*e+comb(d,2)*e*e)%p:continue
   out.append([c,d,p,e,check(c,d,p,e,1,0),check(c,d,p,e,0,1)])
print(json.dumps({'N':len(out),'h2':dict(Counter(v[4][0] for v in out)),'h3':dict(Counter(v[5][0] for v in out)),'both_excluded':sum(v[4][0]==v[5][0]=='EXCLUDED' for v in out),'rows':out},indent=2))
