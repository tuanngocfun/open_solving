from pathlib import Path
import sys,json
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here/'tail'))
from omitted_head import F,defaultdict,h,gcd,S,D,f,old,joint_divfac,prime
q=11;M=35;E=5_000_000;AMAX=24;BMAX=16
us={}
bad=defaultdict(lambda:defaultdict(F));gen=defaultdict(lambda:defaultdict(F)); hd={}
for e,fac in h.smooth_orders(q,E):
   v=dict(fac);a,b=v.get(2,0),v.get(3,0);u=e//(2**a*3**b)
   of=tuple((r,k) for r,k in fac if r>=5)
   w=D**(bool(5 in v or 7 in v))/F(u)
   us[u]=(of,w)
   n=0
   for i in h.branches(a,b):
      p=i*e+1
      if gcd(p,M)!=1:continue
      if not prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r,_ in fac+((q,1),)): n+=1
   if n:
      for d,z in joint_divfac(of):
         hd[d]=z;bad[d][a,b]+=n*w
# generate finite expanded all rows
for u,(of,w) in us.items():
    ds=joint_divfac(of)
    for a in range(AMAX+1):
      ba=2**a*u
      for b in range(BMAX+1):
         e=ba*3**b
         n=sum(gcd(i*e+1,M)==1 for i in h.branches(a,b))
         if n:
           for d,z in ds:
             hd[d]=z;gen[d][a,b]+=n*w
def pref(g):
    out={}
    for a in range(AMAX+1):
      for b in range(BMAX+1):
        out[a,b]=g.get((a,b),0)+out.get((a-1,b),0)+out.get((a,b-1),0)-out.get((a-1,b-1),0)
    return out
def lam(a,b):
    return f(a,b)-(f(a+1,b) if a<AMAX else 0)-(f(a,b+1) if b<BMAX else 0)+(f(a+1,b+1) if a<AMAX and b<BMAX else 0)
total=F(0); badcor=F(0); omitted=F(0); trunc=F(0)
for d,rows in gen.items():
  p=pref(rows);z=pref(bad.get(d,{}))
  for (a,b),m in p.items():
    mu=lam(a,b);delta=z[a,b]
    total+=hd[d]*mu*m*m
    contribution=hd[d]*mu*delta*(2*m-delta)
    badcor+=contribution
    if d>1000 or a>12 or b>7:omitted+=contribution
    else:trunc+=contribution
def fmt(x):return (x*S).numerator//(x*S).denominator
r=next(r for r in old['rows_primary'] if r['q']==q)
print('finite expanded generic M2 lower_S',fmt(total))
print('DFT M2 upper_S',r['exact_ball_qw_rho_hi_S'])
print('finite expanded bad pair deduction lower_S',fmt(badcor))
print('all omitted portion lower_S',fmt(omitted))
print('trunc segment lower_S',fmt(trunc),'old DFT trunc lower_S',r['corr_pos_gcd_lo_S'])
print('generic finite minus all bad_S',fmt(total-badcor))
print('exported head gen_lo_S',r['gen_head_lo_S'])
