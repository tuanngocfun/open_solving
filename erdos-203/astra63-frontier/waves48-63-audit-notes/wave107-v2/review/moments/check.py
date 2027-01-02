import math,json
from collections import Counter
ps=[p for p in range(5,10001) if all(p%k for k in range(2,math.isqrt(p)+1))]
def scan(limit):
 a=[]; b=[]
 for c in range(2,42):
  for d in range(2,42):
   if c==d:continue
   for p in ps:
    if p<c+d:continue
    e=(-8*pow(3,c+d-1,p))%p
    if e in [0,1,p-1]:continue
    u=math.comb(c,2)+c*d*e+math.comb(d,2)*e*e
    if u%p==0:
     (a if p>c+d else b).append((c,d,p,e))
 return a,b
M,O=scan(10000)
print('coefficient orientation (1+z)^c(1+ez)^d',len(M),len(O))
print('one-hole actual C,D:', O)
print('T3 subset',sum(abs(c-d)<=2 or max(c,d)<=15 for c,d,p,e in M))
# W107 uses opposite c,d labels; stock law 9c=7 becomes 9D=7 in actual polynomial convention.
if not all((9*d-7)%p==0 for c,d,p,e in O):raise ValueError('one-hole law')
print('actual orientation 9d=7 verified',len(O))
print('actual vs swapped same ordered roots',len(set(M)&{(d,c,p,e) for c,d,p,e in M}))
# check determinant for dimension-changing active columns correct: solve coefficients using row 0,1,2.
def U(c,d,k,e,p):
 if min(c,d,k)<0:return 0
 return sum(math.comb(c,k-j)*math.comb(d,j)*pow(e,j,p) for j in range(max(0,k-c),min(k,d)+1))%p
checks=0
for c,d,p,e in M:
 for w in range(1,min(c,d)+1):
  m=[[U(c,d,s,e,p),U(c-w,d,s,e,p),U(c,d-w,s,e,p)] for s in (0,1,2)]
  (a,b,f),(g,h,i),(j,k,l)=m
  det=(a*(h*l-i*k)-b*(g*l-i*j)+f*(g*k-h*j))%p
  predicted=w*w*(w+1)*e*(1-e)*pow(2,-1,p)%p
  if det!=predicted or det==0:raise ValueError((c,d,p,e,w,det,predicted))
  checks+=1
print('direct determinants',checks)
# For w=1 need nonzero rows 1,2 after A,B centered: determinant on U2=0
bad=[]
for c,d,p,e in M+O:
 a,b=[U(c-1,d,1,e,p),U(c,d-1,1,e,p)]
 f,g=[U(c-1,d,2,e,p),U(c,d-1,2,e,p)]
 if (a*g-b*f)%p==0:bad.append((c,d,p,e))
print('weight1 singular',len(bad),bad[:8])
