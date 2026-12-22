from fractions import Fraction as F
from math import gcd,lcm,ceil
from collections import defaultdict
import glob,runpy,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.dont_write_bytecode=True
local=runpy.run_path(str(next((ROOT/'w21audit/w19/W19A-08').glob('*.py'))))['local_exact']
M=385
L=[]
for r in (5,7,11):
 t=local(r,M,F(20,17) if r==11 else F(1)); den=lcm(*(v.denominator for v in t.values())); L.append({k:int(v*den) for k,v in t.items()})
a=defaultdict(int); b=defaultdict(int)
for (i,j),v in L[0].items():
 for (k,m),w in L[1].items():
  z=i*k%M,j*m%M; I=i%5==0 or j%5==0; J=k%7==0 or m%7==0
  a[z]+=v*w*(400 if I and J else 340 if I or J else 289); b[z]+=v*w*(400 if I and J else 0)
def route(a,b,mod):
 res=sorted({i for i,j in a}); us=[u for u in range(M) if gcd(u,mod)==1]; fs=[[i for i in res if gcd(u*i+1,M)==1] for u in us]; pos={r:k for k,r in enumerate(res)}
 A=[[sum(a[i,j] for i in I) for j in res] for I in fs]; B=[[sum(b[i,j] for i in I) for j in res] for I in fs]; best=None;arg=None
 for u,aa,bb in zip(us,A,B):
  for v,J in zip(us,fs):
   qa=sum(aa[pos[j]] for j in J);qb=sum(bb[pos[j]] for j in J)
   if qa and (best is None or qb*best[1]<qa*best[0]):best=qb,qa;arg=(u,v)
 R=1-F(3,20)*F(*best); suf=99984806355000000000000; h=2787779222911843374799054
 print(len(us)**2,len(a),arg,F(*best),R,ceil(suf*R),h-suf+ceil(suf*R),flush=True)
route(a,b,35)
c=defaultdict(int);d=defaultdict(int)
for (i,j),v in a.items():
 for (k,m),w in L[2].items():
  z=i*k%M,j*m%M;c[z]+=v*w;d[z]+=b[i,j]*w
route(c,d,385)
