import math,json
from functools import lru_cache
from sympy import Poly, symbols, gcd
R=symbols('R')
def prime(p):return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
def check(c,p,e):
 @lru_cache(None)
 def U(a,b,s):
  if min(a,b,s)<0:return 0
  # independent generating polynomial by repeated multiplication
  if s==0:return 1
  if a:return (U(a-1,b,s)+U(a-1,b,s-1))%p
  if b:return (U(a,b-1,s)+e*U(a,b-1,s-1))%p
  return 0
 def add(a,b,k=1):
  r=a.copy()
  for m,v in b.items():
   r[m]=(r.get(m,0)+k*v)%p
   if not r[m]:del r[m]
  return r
 def mul(a,b):
  r={}
  for (i,j),v in a.items():
   for (k,l),u in b.items():
    m=(i+k,j+l);r[m]=(r.get(m,0)+v*u)%p
  return {m:v for m,v in r.items() if v}
 def evalp(f,x,y):return sum(v*pow(x,i,p)*pow(y,j,p) for (i,j),v in f.items())%p
 cap=2*c
 A=[{(0,0):1},{}]
 for w in range(2,cap+1):
  A.append({(i,j):math.comb(i+j,i)%p for i in range(w//2+1) for j in range(w//3+1) if 2*i+3*j==w})
 S=[A,[{(0,0):1},{}],[{(0,0):1},{}],[{(0,0):1},{}]]
 hit=[None,None,None]; mixed=None; mixed_g=None; atcap=None
 for w in range(2,cap+1):
  # only valid rows, 0..2 always necessary.
  rhs=[]
  for s in (0,1,2):
   f={}
   for i in range(w+1):
    for j in range(w-i+1):
     for l in range(w-i-j+1):
      h=w-i-j-l
      if max(j,l,h)>=w or l>=len(S[2]) or h>=len(S[3]):continue
      u=U(c-l,c-h,s+i)
      if not u:continue
      f=add(f,mul(mul(S[0][i],S[1][j]),mul(S[2][l],S[3][h])), -u)
   rhs.append(f)
  n=3 if w<=c else 1
  mat=[[U(c,c,s),U(c-w,c,s),U(c,c-w,s)][:n] for s in (0,1,2)]
  # independent Gaussian
  for k in range(n):
   z=next(i for i in range(k,3) if mat[i][k])
   mat[k],mat[z]=mat[z],mat[k];rhs[k],rhs[z]=rhs[z],rhs[k]
   inv=pow(mat[k][k],-1,p);mat[k]=[v*inv%p for v in mat[k]];rhs[k]=add({},rhs[k],inv)
   for i in range(3):
    if i==k:continue
    v=mat[i][k];mat[i]=[(a-v*b)%p for a,b in zip(mat[i],mat[k])];rhs[i]=add(rhs[i],rhs[k],-v)
  for i in range(1,4):S[i].append(rhs[i-1] if i<=n else {})
  for f in rhs[n:]:
   for k,(x,y) in enumerate([(1,0),(0,1)]):
    if hit[k] is None and evalp(f,x,y):hit[k]=w
   if f and hit[2] is None:
    jmin=min(j for i,j in f)
    poly=Poly(sum(v*R**((j-jmin)//2) for (i,j),v in f.items()),R,modulus=p)
    mixed_g=poly.monic() if mixed_g is None else gcd(mixed_g,poly).monic()
    # strip R factors (nonzero)
    if mixed_g.degree()==0:hit[2]=w
  if w==c+3:atcap=hit.copy()
  if all(v is not None for v in hit):break
 if atcap is None:atcap=[v if v is not None and v<=c+3 else None for v in hit]
 split=[]
 for k,(x,y) in enumerate([(1,0),(0,1)]):
  if hit[k] is not None: continue
  if k==1 and p%3!=1:
   split.append({'branch':k,'reason':'A cubic cannot split'});continue
  # if A splits all nonzero h2 or h3 normalize by scaling to 1.
  Aroots=[r for r in range(p) if (r**3-x*r-y)%p==0]
  if len(Aroots)!=3:
   split.append({'branch':k,'reason':'A cubic cannot split'});continue
  counts=[]
  for i in (1,2,3):
   n=2*c-1 if i==1 else c
   seq=[evalp(f,x,y) for f in S[i][:n+1]]
   if i==1:
    inv=[1]
    for w in range(1,n+1):inv.append(-sum(seq[j]*inv[w-j] for j in range(1,w+1))%p)
    seq=inv
   roots=[r for r in range(p) if sum(v*pow(r,n-j,p) for j,v in enumerate(seq))%p==0]
   counts.append(len(roots))
  split.append({'branch':k,'BCD_root_counts':counts,'required':[2*c-1,c,c]})
 # splitting of centered triple cubic z^3-h2*z-h3: pure h2 iff square h2 possible; pure h3 requires p=1 mod3
 return {'c':c,'p':p,'m':pow(e,-1,p),'e':e,'first_obstruction':hit,'cap_c3':atcap,'pure_h3_split_possible':p%3==1,'split':split}
roots=[]
for c in range(4,42):
 for p in range(2*c,10001):
  if not prime(p):continue
  e=-8*pow(3,2*c-1,p)%p
  if e in (0,1,p-1):continue
  if (c*(c-1)*(1+e*e)+2*c*c*e)%(2*p)==0 or ((c*(c-1)//2)*(1+e*e)+c*c*e)%p==0:
   roots.append((c,p,e))
rows=[]
for c,p,e in roots:
 if (c,p) not in {(5,131),(5,601),(9,19),(13,31),(13,47),(13,89),(13,281),(13,1459),(20,61)}:continue
 row=check(c,p,e); rows.append(row); print(json.dumps(row),flush=True)
print('TOTAL',len(rows),'FULL C3',sum(all(r['cap_c3']) for r in rows),'MIXED C3',sum(r['cap_c3'][2]!=None for r in rows),'FULL 2C',sum(all(r['first_obstruction']) for r in rows),flush=True)
