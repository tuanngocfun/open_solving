import itertools as it, random, math, json
q=29
rng=random.Random(203)
def e(S):
 a=[1]+[0]*len(S)
 for x in S:
  for i in range(len(S),0,-1):a[i]=(a[i]+x*a[i-1])%q
 return a
def h(S,w):
 E=e(S);a=[1]
 for i in range(1,w+1):a.append(sum((-1)**(j+1)*E[j]*a[i-j] for j in range(1,min(i,len(S))+1))%q)
 return a
def mul(P,Q):
 r={}
 for (i,j),a in P.items():
  for (k,l),b in Q.items():r[i+k,j+l]=(r.get((i+k,j+l),0)+a*b)%q
 return r
def powlin(a,b,n):
 return {(i,n-i):math.comb(n,i)*pow(a,i,q)*pow(b,n-i,q)%q for i in range(n+1)}
def deriv(S,x):
 return math.prod((x-y)%q for y in S if x!=y)%q
def comps(n,k):
 if k==1:
  if n>=0:yield (n,)
 else:
  for i in range(n+1):
   for r in comps(n-i,k-1):yield (i,)+r
def check(A,B,forms,u,v):
 D=sum(len(C) for a,b,C in forms);w=D+u+v-len(A)-len(B)+2
 direct=sum(pow(x,u,q)*pow(y,v,q)*math.prod((a*x+b*y-c)%q for a,b,C in forms for c in C)*pow(deriv(A,x)*deriv(B,y)%q,-1,q) for x in A for y in B)%q
 if w<0:return direct==0
 ha,hb=h(A,w),h(B,w);es=[e(C) for a,b,C in forms]
 total=0
 for t in comps(w,len(forms)+2):
  da,db,*d=t; coef=ha[da]*hb[db];poly={(0,0):1}
  for (a,b,C),E,j in zip(forms,es,d):
   if j>len(C):coef=0;break
   coef=coef*(-1)**j*E[j]%q
   if not coef:break
   poly=mul(poly,powlin(a,b,len(C)-j))
  if coef:total=(total+coef*poly.get((len(A)-1-u+da,len(B)-1-v+db),0))%q
 return total==direct
count=0
for i in range(240):
 A=rng.sample(range(q),rng.randint(2,5));B=rng.sample(range(q),rng.randint(2,5))
 forms=[(1,m,rng.sample(range(q),rng.randint(1,3))) for m in rng.sample(range(1,q),rng.randint(1,4))]
 u,v=rng.randrange(3),rng.randrange(3)
 if not check(A,B,forms,u,v):raise RuntimeError((A,B,forms,u,v))
 count+=1
print('PASS',count,'direct-vs-expanded identities over varying degrees and 3–6 total directions')
