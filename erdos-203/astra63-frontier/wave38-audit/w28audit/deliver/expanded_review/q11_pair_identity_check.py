#!/usr/bin/env python3
"""Exact direct all-pair check for q11 finite E=5M, versus C1/C2 decomposition."""
from head_correct_joint_reprice import h,isprime,h_div,F,D,S,rho,f,gcd,defaultdict
from math import lcm
q=11;M=35;E=5_000_000
rows=[]
for e,fac in h.smooth_orders(q,E):
 v=dict(fac);a,b,c,k=(v.get(r,0) for r in (2,3,5,7))
 u=e;vq=0
 while u%q==0:u//=q;vq+=1
 n=bad=0
 for i in h.branches(a,b):
  p=i*e+1
  if gcd(p,M)!=1:continue
  n+=1
  if not isprime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r,k0 in fac+((q,1),)):bad+=1
 if n:rows.append((a,b,c,k,vq,n,bad))
# direct integer exact sum of kernel over ordered pairs touching bad endpoint
amax,bmax,cmax,kmax,vmax=(max(r[i] for r in rows) for i in range(5))
rho_lcm=lcm(*(x.denominator for x in rho.values()))
den=17*rho_lcm
k2=[2**(amax-a) for a in range(amax+1)];k3=[3**(bmax-b) for b in range(bmax+1)]
k5=[5**(cmax-c) for c in range(cmax+1)];k7=[7**(kmax-k) for k in range(kmax+1)];kq=[q**(2*vmax-v) for v in range(2*vmax+1)]
den*=k2[0]*k3[0]*k5[0]*k7[0]*kq[0]
rho_num={k:x.numerator*(rho_lcm//x.denominator) for k,x in rho.items()}
ans=0
for i,(a,b,c,k,v,n,d) in enumerate(rows):
 for aa,bb,cc,kk,vv,nn,dd in rows[i:]:
  A,B,C,K=max(a,aa),max(b,bb),max(c,cc),max(k,kk)
  count=d*nn+n*dd-d*dd
  if not count:continue
  # doubling ordered off-diagonals; diagonal count n^2-(n-d)^2 includes distinct candidate branches sharing e
  mul=1 if (a,b,c,k,v)==(aa,bb,cc,kk,vv) else 2
  ans+=mul*count*(20 if C or K else 17)*rho_num[min(A,4),min(B,2)]*k2[A]*k3[B]*k5[C]*k7[K]*kq[v+vv]
direct=F(ans,den)

# C1/C2 prefix calculation on SAME finite census.
bad=[defaultdict(lambda:defaultdict(F)) for _ in range(3)]
gen=[defaultdict(lambda:defaultdict(F)) for _ in range(2)]; hd=[{},{}]
for a,b,c,k,v,n,d in rows:
  has=bool(c or k);w=F(1,5**c*7**k*q**v)
  fac=tuple((r,z) for r,z in [(5,c),(7,k)] if z)
  for divisor,hval in h_div(fac,1):
   hd[0][divisor]=hval; gen[0][divisor][a,b]+=n*w*(D if has else 1)
   if not has and d:bad[0][divisor][a,b]+=d*w
   if has and d:bad[2][divisor][a,b]+=D*d*w
  for divisor,hval in h_div(fac,2):
   hd[1][divisor]=hval;gen[1][divisor][a,b]+=n*w
   if has and d:bad[1][divisor][a,b]+=d*w
grid=[(a,b) for a in range(amax+1) for b in range(bmax+1)]
lam={ (a,b): f(a,b)-(f(a+1,b) if a<amax else 0)-(f(a,b+1) if b<bmax else 0)+(f(a+1,b+1) if a<amax and b<bmax else 0) for a,b in grid}
def pref(g):
 out={}
 for a,b in grid:out[a,b]=g.get((a,b),0)+out.get((a-1,b),0)+out.get((a,b-1),0)-out.get((a-1,b-1),0)
 return out
C=[F(0),F(0)];cross=F(0)
for j in (0,1):
 for d,g in bad[j].items():
  z=pref(g);m=pref(gen[j][d])
  C[j]+=hd[j][d]*(D if j else 1)*sum(lam[k]*z[k]*(2*m[k]-z[k]) for k in grid)
  if j==0:
   z2=pref(bad[2].get(d,{}))
   cross+=2*hd[0][d]*sum(lam[k]*z[k]*z2[k] for k in grid)
computed=C[0]+C[1]-cross
if computed!=direct:raise RuntimeError((computed,direct))
print('orders',len(rows),'admitted',sum(r[5] for r in rows),'bad',sum(r[6] for r in rows))
print('DIRECT EXACT',direct,'FLOOR_S',int(direct*S))
print('C1/C2 EXACT',computed,'FLOOR_S',int(computed*S))
print('EXACT MATCH PASS')
