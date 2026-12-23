#!/usr/bin/env python3
"""Finite rectangle Model B head correction with exact C1/C2 partition.
No inherited DFT subtraction used; reserve W21 generic DFT upper and genuine-pair lower savings."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import gcd
here=Path(__file__).resolve().parents[1]
base=Path(sys.argv[1]) if len(sys.argv)>1 else here/'prior_w21'
sys.path.insert(0,str((base/'w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine').resolve()))
import w15b03_heavy16 as h
rho={(x['A'],x['B']):F(x['rho_exact']) for x in json.loads((base/'w17audit/deliver/rho_table.json').read_text())['buckets'].values()}
old={r['q']:r for r in json.loads(next(base.rglob('w21a01_modelb_head_q11_23_results.json')).read_text())['rows_primary']}
S=10**24;D=F(20,17);delta=F(3,20)
@lru_cache(None)
def isprime(p):
 if p<2:return False
 for r in h.primes_upto(3200):
  if r*r>p:return True
  if p%r==0:return p==r
 raise RuntimeError('primality range')
@lru_cache(None)
def h_div(fac,case):
 out=[(1,F(1))]
 for r,v in fac:
  if r<5 or (case==1 and r<11):continue
  inv=F(1) if r<11 else 1/D
  opts=[(r**j,inv*(r**j-r**(j-1)) if j>1 else inv*r-1) for j in range(1,v+1)]
  out += [(d*p,hv*hp) for d,hv in out for p,hp in opts]
 return tuple(out)
def f(A,B):return rho[min(A,4),min(B,2)]/F(2**A*3**B)
def floor(z):return (z*S).numerator//(z*S).denominator
def ceil(z):return -(-(z*S).numerator//(z*S).denominator)
def run(q,E=5_000_000,Amax=24,Bmax=16):
 M=old[q]['M'];us={};bad=[defaultdict(lambda:defaultdict(F)) for _ in range(3)]
 gen=[defaultdict(lambda:defaultdict(F)) for _ in range(2)]
 hh=[{},{}];adm=nbad=surv=0
 for e,fac in h.smooth_orders(q,E):
  v=dict(fac);a,b=v.get(2,0),v.get(3,0);u=e//(2**a*3**b)
  odd=tuple((r,k) for r,k in fac if r>=5)
  j=bool(5 in v or 7 in v);w=D**sum(r>=11 for r,k in odd)/F(u)
  us[u]=(odd,j,w)
  n=0
  for i in h.branches(a,b):
   p=i*e+1
   if gcd(p,M)!=1:continue
   adm+=1
   if not isprime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r,k in fac+((q,1),)):
    n+=1;nbad+=1
   else:surv+=1
  if not n:continue
  if j:
   for d,hv in h_div(odd,2):
    hh[1][d]=hv;bad[1][d][a,b]+=n*w
   # For C1 overlap, only divisors at >=11, and D weight for C2 bad endpoint.
   for d,hv in h_div(odd,1):
    bad[2][d][a,b]+=D*n*w
  else:
   for d,hv in h_div(odd,1):
    hh[0][d]=hv;bad[0][d][a,b]+=n*w
 # Finite expanded generic rows, without primality checks; use support-partition exact weights.
 for u,(fac,j,w) in us.items():
  ds=[[(d,hv) for d,hv in h_div(fac,case) if d in bad[case-1]] for case in (1,2)]
  for a in range(Amax+1):
   for b in range(Bmax+1):
    e=pow(2,a,M)*pow(3,b,M)*(u%M)%M
    n=sum(gcd(i*e+1,M)==1 for i in h.branches(a,b))
    if not n:continue
    for d,hv in ds[0]:gen[0][d][a,b]+=n*w*(D if j else 1)
    for d,hv in ds[1]:gen[1][d][a,b]+=n*w
 grid=[(a,b) for a in range(Amax+1) for b in range(Bmax+1)]
 lamb={(a,b):f(a,b)-(f(a+1,b) if a<Amax else 0)-(f(a,b+1) if b<Bmax else 0)+(f(a+1,b+1) if a<Amax and b<Bmax else 0) for a,b in grid}
 if min(lamb.values())<0:raise RuntimeError('negative lambda')
 def pref(g):
  out={}
  for a,b in grid:out[a,b]=g.get((a,b),0)+out.get((a-1,b),0)+out.get((a,b-1),0)-out.get((a-1,b-1),0)
  return out
 Corr=F(0); C=[F(0),F(0)];Cross=F(0)
 for j in (0,1):
  for d,rows in bad[j].items():
   db=pref(rows); gm=pref(gen[j][d]); hd=hh[j][d]
   if any(gm[k]<db[k] for k in grid):raise RuntimeError('bad exceeds generic')
   s=sum(lamb[k]*db[k]*(2*gm[k]-db[k]) for k in grid)
   C[j]+=hd*s*(D if j else 1)
   if j==0:
    ob=pref(bad[2].get(d,{}))
    Cross+=2*hd*sum(lamb[k]*db[k]*ob[k] for k in grid)
 Corr=C[0]+C[1]-Cross
 r=old[q]
 if (adm,nbad,surv)!=(r['stats']['n_adm'],r['stats']['n_bad'],r['stats']['n_surv']):raise RuntimeError('census mismatch')
 corr_S=floor(Corr)
 pg_hi=int(r['exact_ball_qw_rho_hi_S'])-corr_S
 remainder=pg_hi-int(r['gen_head_lo_S'])
 if remainder<0:raise RuntimeError('tail oversubtraction')
 m2=F(pg_hi-int(r['comb_aff_dir_all_save_lo_S']),S)
 mu=F(int(r['mu_hi_ceil_S']),S)
 if m2<0:raise RuntimeError('negative m2')
 v=mu-delta*mu*mu/m2 if mu<=m2/(2*delta) else m2/(4*delta)
 cap=ceil(v/(1-delta))
 print(json.dumps(dict(q=q,odd_parts=len(us),admissible=adm,bad=nbad,surv=surv,C1_floor_S=floor(C[0]),C2_floor_S=floor(C[1]),cross_ceil_S=ceil(Cross),corr_floor_S=corr_S,old_corr_S=int(r['corr_pos_gcd_lo_S']),tail_rem_S=remainder,m2_S=int(m2*S),new_charge_S=cap,old_charge_S=int(r['stg_d2d4_all_scarf_ceil_S']),saving_vs_old_S=int(r['stg_d2d4_all_scarf_ceil_S'])-cap)),flush=True)
if __name__=='__main__':
 qs=[int(x) for x in sys.argv[2:]] or [11,13,17,19,23]
 for q in qs:run(q)
