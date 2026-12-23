from analytic_interval import *
import random
from pathlib import Path
random.seed(203)
def check(x,msg):
 if not x:raise RuntimeError(msg)
for name,l,l2,w in [('exact_q29_p59_ell13.json',13,1,385),('exact_q29_p59_ell23.json',23,1,385),('exact_q29_p59_ell13_17_w5.json',13,17,5)]:
 x=json.loads(Path(__file__).with_name(name).read_text()); y=solve(29,59,58,l,l2,w)
 check(F(y['tail_low'])<=F(x['tail_mass'])<=F(y['tail_high']),'exact mass outside interval')
 check(y['charge_floor']==x['charge_floor_S'],'wrong floor')
 print(name,'PASS')
for q,p,f,l,l2,w in [(29,59,58,13,1,385),(31,311,155,17,19,5),(37,149,148,23,1,385),(41,83,82,13,17,5)]:
 x=solve(q,p,f,l,l2,w,cap=1)
 check(F(x['tail_low'])==0 and x['charge_ceil']<=1,'finite cap mismatch')
 print('cap1',q,p,l,l2,w,'PASS')
# native tests: arbitrary sparse residue arrays with near-128-bit products,
# independent Python integer oracle and explicit arithmetic overflow detection.
if Path(__file__).with_name('accel.so').exists():
 for _ in range(100):
  M=random.randint(2,30)
  a={r:(x:=random.randrange(2**120),x+random.randrange(2**120)) for r in range(M) if random.random()<0.7}
  b={r:(x:=random.randrange(2**120),x+random.randrange(2**120)) for r in range(M) if random.random()<0.7}
  C=defaultdict(lambda:[0,0])
  for r,(lo,hi) in a.items():
   for s,(ll,hh) in b.items():
    k=C[r*s%M];k[0]+=lo*ll;k[1]+=hi*hh
  check(native_conv(a,b,M)=={k:(lo//T,(hi+T-1)//T) for k,(lo,hi) in C.items() if hi},'native arithmetic mismatch')
 try:native_conv({0:(2**128-1,2**128-1),1:(2**128-1,2**128-1)},{0:(2**128-1,2**128-1)},2)
 except ValueError:pass
 else:raise RuntimeError('accepted 256-bit overflow')
 print('native random fixtures 100/100, overflow rejection PASS')
