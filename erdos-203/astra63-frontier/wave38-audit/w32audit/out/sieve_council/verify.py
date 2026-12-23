"""Independent arithmetic verification: exact residue mass plus finite unique shapes."""
import json
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import prod,isqrt,gcd,lcm
from itertools import combinations
P=Path(__file__).resolve().parent.parent/'sieve_release'
S=10**24;D=F(20,17);U=400000000
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads((P/'rho_table.json').read_text())['buckets'].values()}
def ck(b,msg):
 if not b:raise RuntimeError(msg)
def prime(n):return n>=2 and all(n%k for k in range(2,isqrt(n)+1))
def fact(n):
 out={}
 for p in range(2,isqrt(n)+1):
  if n%p==0:
   a=0
   while n%p==0:n//=p;a+=1
   out[p]=a
  if n==1:break
 if n!=1:out[n]=1
 return out
def allowed(a,b):return ([1] if a>=1 and (a<3 or b==0) else [])+([2] if (a>=2 and b>=1) or (a==b==0) else [])
def partners(q):
 z=[]
 for f in range(q,40000,q):
  v=fact(f)
  if max(v)!=q:continue
  for i in allowed(v.get(2,0),v.get(3,0)):
   p=i*f+1
   if prime(p) and pow(2,f,p)==pow(3,f,p)==1 and all(pow(2,f//r,p)!=1 or pow(3,f//r,p)!=1 for r in v):z.append((p,f))
  if len(z)>=10:return z[:10]
 raise RuntimeError("insufficient partners")
def coeff(q):
 vals=[F(n-F(3*q,20),q*F(17,20)*(n*(n-1)//2)) for n in range(2,4*q) if n>F(3*q,20)]
 return max(vals)
def verify_ledger():
 total=0;old=0
 for q in [29,31,37,41]:
  expected=set(partners(q));seen=set();sub=0
  for x in sorted((P/'rows').glob(f'q{q}_p*.json')):
   r=json.loads(x.read_text());pair=(r['p'],r['f']);ck(pair in expected and pair not in seen and r['q']==q,'partner bijection');seen.add(pair)
   C=S*coeff(q)*q*q
   ss=r['singles'];dd=r['doubles']
   ck(len(ss)==4 and len(dd)==6,'mask count')
   ck({(x['ell'],x['ell2'],x['wheel']) for x in ss}=={(ell,1,385) for ell in [13,17,19,23]},'single set')
   ck({(x['ell'],x['ell2'],x['wheel']) for x in dd}=={(a,b,5) for a,b in combinations([13,17,19,23],2)},'double set')
   for t in ss+dd:
    ck((t['q'],t['p'],t['f'],t['U'])==(q,*pair,U),'mismatch input')
    a,b=F(t['tail_low']),F(t['tail_high']);ck(0<=a<=b,'interval order')
    ck(int(C*a)==t['charge_floor'] and -((-C*b).numerator//(-C*b).denominator)==t['charge_ceil'],'rounding')
   lo=C*(sum(F(x['tail_low']) for x in ss)-sum(F(x['tail_high']) for x in dd))
   hi=C*(sum(F(x['tail_high']) for x in ss)-sum(F(x['tail_low']) for x in dd))
   flo=lo.numerator//lo.denominator;ck(flo==hi.numerator//hi.denominator>=0,'uncertain floor')
   sub+=flo
   if q==29:old+=next(t['charge_floor'] for t in ss if t['ell']==13)
  ck(seen==expected,'missing rows');print(q,len(seen),sub);total+=sub
 ck(total==76705683524501379841 and old==5449350720198247656,'mismatch sum')
 print("all 40: ",total, "old",old,"net",total-old,flush=True)
def rederive(q,p,f,ell,ell2,wheel):
 mod=ell*ell2*wheel;L=ell*ell2;vs=fact(f);prs=[r for r in range(2,q+1) if prime(r)]
 def weight(r,k):
  j=vs.get(r,0)
  if r==q:return F(1,r**(k+j))
  return (D if 11<=r<q and (j or k) else 1)*F(1,r**max(j,k))
 # local arrays normalize exactly to lcm denominator, multiply integer weights
 def enc(a):
  den=lcm(*(v.denominator for v in a.values()));return ({k:int(v*den) for k,v in a.items()},den)
 def conv(a,b):
  A,d=a;B,e=b; out=defaultdict(int)
  for i,v in A.items():
   for j,w in B.items():out[i*j%mod]+=v*w
  return dict(out),d*e
 def interp(r,first,last=None):
  out=defaultdict(F); k=first
  if last is not None:
   for j in range(first,last+1):out[pow(r,j,mod)]+=weight(r,j)
  else:
   # last transitional terms exactly once, use cycle in residue ring thereafter.
   pivot=max(vs.get(r,0),1,first)
   for j in range(first,pivot):out[pow(r,j,mod)]+=weight(r,j)
   j=pivot;z=pow(r,j,mod);period=1;zz=z*r%mod
   while zz!=z:
    zz=zz*r%mod;period+=1;ck(period<=mod,'bad cycle')
   for j in range(pivot,pivot+period):out[pow(r,j,mod)]+=weight(r,j)/(1-F(1,r**period))
  return enc(out)
 odd=({1:1},1)
 for r in prs:
  if r>=11:odd=conv(odd,interp(r,1 if r==q else 0))
 # independent signed correction in exact arithmetic (no interval).
 z=conv(conv(odd,interp(5,0)),interp(7,0))
 def scale(t,v):return ({k:x*v.numerator for k,x in t[0].items()},t[1]*v.denominator)
 def plus(a,b):
  den=lcm(a[1],b[1]);d=defaultdict(int)
  for t in (a,b):
   for k,v in t[0].items():d[k]+=v*(den//t[1])
  ck(all(v>=0 for v in d.values()),'negative mass')
  return dict(d),den
 if vs.get(5,0) or vs.get(7,0):odd=scale(z,D)
 else:odd=plus(scale(z,D),scale(odd,1-D))
 O,od=odd; by=defaultdict(list)
 for k,v in O.items():by[k%L].append((k,v))
 total=F(0)
 for a,ah in [(0,0),(1,1),(2,2),(3,3),(4,None)]:
  for b,bh in [(0,0),(1,1),(2,None)]:
   ev,ed=conv(interp(2,a,ah),interp(3,b,bh))
   for i in allowed(a,b):
    s=0
    for x,w in ev.items():
     if gcd(i*x,L)>1:continue
     for y,v in by[-pow(i*x,-1,L)%L]:
      if gcd(i*x*y+1,wheel)==1:s+=w*v
    total+=F(s,od*ed)*rho[min(max(a,vs.get(2,0)),4),min(max(b,vs.get(3,0)),2)]
 # shape enumeration via incremental product of independent factors (different from recursion in producer)
 shape=[(q,(1,))]
 for r in reversed(prs):
  if r==q:
   shape=[];e=q;k=1
   while e<=U:shape.append((e,(k,)));e*=q;k+=1
   continue
  nxt=[]
  for e,ks in shape:
   k=0
   while e<=U:nxt.append((e,(k,)+ks));e*=r;k+=1
  shape=nxt
 ck(len({e for e,_ in shape})==len(shape),'shape duplicate')
 fin=F(0);cnt=0
 for e,ks in shape:
  a,b=ks[:2]
  for i in allowed(a,b):
   if (i*e+1)%L or gcd(i*e+1,wheel)!=1:continue
   fac=rho[min(max(a,vs.get(2,0)),4),min(max(b,vs.get(3,0)),2)]
   if any((vs.get(5,0),vs.get(7,0),ks[2],ks[3])):fac*=D
   for r,k in zip(prs,ks):fac*=weight(r,k)
   fin+=fac;cnt+=1
 val=total-fin
 x=json.loads((P/'rows'/f'q{q}_p{p}.json').read_text())
 xx=next(z for z in x['singles']+x['doubles'] if (z['ell'],z['ell2'],z['wheel'])==(ell,ell2,wheel))
 ck(cnt==xx['count'] and F(xx['tail_low'])<=val<=F(xx['tail_high']),'exact parity')
 C=S*coeff(q)*q*q
 ck(int(C*val)==xx['charge_floor'],'exact floor')
 print(q,p,ell,ell2,wheel,'exact mass/finite debit/floor pass',cnt,xx['charge_floor'],flush=True)
if __name__=='__main__':
 verify_ledger()
 rederive(31,311,155,17,19,5)
 rederive(37,2221,2220,13,1,385)
 rederive(41,83,82,13,1,385)
