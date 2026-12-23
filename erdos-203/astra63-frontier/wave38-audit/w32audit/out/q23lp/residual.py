from pathlib import Path
from fractions import Fraction as F
import sys,json,runpy
r=Path.cwd(); p=r/'w29audit'; prior=r/'w28audit/deliver/prior_w21'; bundles=r/'w28audit/bundles/wave28'; src=p/'Wave30/track2_prefix/w30_s4_scale.py'
source=src.read_text().replace('need(len(parts) == 3,','need(len(parts) == 6,').replace('return int(parts[0]), int(parts[1]), int(parts[2])','return tuple(map(int,parts))')
a={'__name__':'local_replay'};exec(compile(source,str(src),'exec'),a)
for name in ('w17a01_heavy16_m385.py','w15b03_heavy16.py','w21a02_modelb_heavy16.py'):
 f=next(prior.rglob(name)); sys.path.insert(0,str(f.parent))
source=bundles/'w28b01_q43_47_53_modelb_100m.py'; scope={'__name__':'replay_s4'};exec(compile(source.read_text(),str(source),'exec'),scope)
rho={(v['A'],v['B']):F(v['rho_exact']) for v in json.loads((prior/'w17audit/deliver/rho_table.json').read_text())['buckets'].values()}
a['run_cpp_kernel'].__globals__['KERNEL_BIN']=r/'w32audit/out/q23lp/kernel'
q=23; S=10**24
data=scope['compute_head_modelb_mr'](q,385,5_000_000,5000,rho); surv,stats=data[-2:]
core={47,139,277,829,1657,3313}
if len(surv)!=883 or not core.issubset(set(row[0] for row in surv)):raise RuntimeError("census")
# Independently reconstruct generic genuine pair lower sum, all ordered including diagonal.
from math import gcd
from functools import lru_cache
rows=[]
for p0,e,i,aa,bb,fac,w in surv:
 vq=scope['v_p'](e,q)
 odd=e//(2**aa*3**bb*q**vq)
 rows.append((aa,bb,vq,odd,frozenset(r for r,v in fac if 11<=r<q),odd%5==0 or odd%7==0))
@lru_cache(None)
def generic(a,b,k,l,u,v,n,j):
 ma=max(a,k);mb=max(b,l)
 return rho[(min(ma,4),min(mb,2))]*F(20,17)**(n+j)*gcd(u,v)/(2**ma*3**mb*u*v)
generic_head_lo=0
for ii,(aa,bb,qi,u,s1,h1) in enumerate(rows):
 for jj in range(ii,len(rows)):
  a2,b2,qj,v,s2,h2=rows[jj]
  z=generic(aa,bb,a2,b2,u,v,len(s1|s2),int(h1 or h2))/q**(qi+qj)
  z*=S*(1 if ii==jj else 2)
  generic_head_lo+=z.numerator//z.denominator
old_generic_lo=32721445352135304309507
if generic_head_lo<old_generic_lo: raise RuntimeError(f'generic head lower mismatch {generic_head_lo} {old_generic_lo}')
surv=[x for x in surv if x[0] not in core]
off,*_=a['run_cpp_kernel'](q,surv,rho,scope,{},{},{})
diag=F(0)
for p,e,i,a,b,fac,w in surv:
 vq=scope['v_p'](e,q)
 diag+=w*rho[(min(4,a),min(2,b))]/(e*q**vq)
ceil=lambda v: -(-(v.numerator*S)//v.denominator)
# corrected generic q23 bound minus positive finite generic lower; inherited whole-law envelope.
# No deduct for core-tail, so includes every residual tail pair, possibly overpays.
old_pghi=252710926559904739372607-208401334106597568368374
tail=old_pghi-old_generic_lo
if tail!=11588147101171866694726:raise RuntimeError('tail')
m2=tail+off+ceil(diag)
print(json.dumps(dict(core=sorted(core),residual_count=len(surv),generic_head_lo_S=generic_head_lo,old_generic_lo_S=old_generic_lo,tail_S=tail,off_S=off,diag_S=ceil(diag),m2_upper_S=m2),indent=2))
