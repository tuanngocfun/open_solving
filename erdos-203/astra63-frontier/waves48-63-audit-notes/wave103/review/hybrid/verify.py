import json,hashlib,math,itertools,sys
from collections import Counter,defaultdict
from pathlib import Path
from functools import lru_cache
report=json.loads(Path(sys.argv[1]).read_text()); out=Path(sys.argv[2])
N=2000; MASK=(1<<N)-1
def check(t,msg):
 if not t:raise ValueError(msg)
def hashlist(p):return hashlib.sha256(','.join(map(str,p)).encode()).hexdigest()
def sieve(n):
 b=bytearray(b'\x01')*(n+1);b[:2]=b'\0\0'
 for p in range(2,math.isqrt(n)+1):
  if b[p]:b[p*p::p]=b'\0'*((n-p*p)//p+1)
 return [p for p in range(5,n+1) if b[p]]
def trial(n): return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))
def residues(p):
 a=[pow(2,i,p) for i in range(40)];b=[pow(3,j,p) for j in range(50)]
 return [x*y%p for x in a for y in b]
@lru_cache(None)
def buckets(p):
 d=defaultdict(int)
 for i,r in enumerate(residues(p)):d[r]|=1<<i
 return d
def fan(core,tail):
 masks=[]
 for p in tail:
  v=sorted(((m.bit_count(),m) for m in buckets(p).values()),reverse=True)
  masks.append(v)
 best=-1; states=0; parts=None
 for rs in itertools.product(*(buckets(p).items() for p in core)):
  U=0
  for r,m in rs:U|=m
  gap=MASK^U; base=U.bit_count();ss=0
  for vv in masks:
   mx=0
   for n,m in vv:
    if n<=mx:break
    mx=max(mx,(m&gap).bit_count())
   ss+=mx
  states+=1
  val=base+ss
  if val>best:best=val;parts=(base,ss,[r for r,m in rs])
 return {'B':best,'states':states,'max_terms':parts}
pools={}
for k,p in report['pinned_period_pools'].items():
 L=int(k);P=p['pool_primes'];check(len(set(P))==len(P)==p['pool_size'],'pool size');check(hashlist(P)==p['pool_sha256'],'pool hash');check(all(trial(q) and pow(2,L,q)==pow(3,L,q)==1 for q in P),'prime/member')
 if p['exact_completely_factored']:
  g=math.gcd(2**L-1,3**L-1)
  for q in P:
   while g%q==0:g//=q
  check(g==1,'full GCD')
 pools[L]=P
print('all pinned pool hashes/membership/primality and two complete small GCDs pass',flush=True)
weights={p:max(Counter(residues(p)).values()) for p in sieve(200000) if p>100}
print('weights on all primes 100<q<=200k computed',len(weights),flush=True)
results=[]
for row in report['joint_center_coupled_failed_4_at_200k']:
 L=row['L'];P=pools[L]; C=[p for p in P if p in (5,7,11,13)];T=[p for p in P if p not in C];K=row['reported_K']; qmin=row['q_min'];candidates=sorted((p for p in weights if p>qmin and p not in P),key=lambda p:(-weights[p],p)); Q=candidates[:K]
 check(Q==row['Q_ext_primes'],'external list')
 check(hashlist(Q)==row['Q_ext_sha256'],'external hash')
 check(sum(weights[p] for p in Q)==row['sum_w_ext_S'],'sum weights')
 b=fan(C,T);c=fan(C,T+Q);
 check(b['B']==row['base_B_C'],'base bound')
 check(c['B']==row['coupled_B_C'],'coupled bound')
 # Independently confirm larger K prefix maximum and next step
 Kmax=row['exact_coupled_K_max_at_200k']['K_max_coupled_200k'];cmax=fan(C,T+candidates[:Kmax]);cnext=fan(C,T+candidates[:Kmax+1])
 check(cmax['B']==row['exact_coupled_K_max_at_200k']['B_C_at_K_max_coupled'] and cmax['B']<N<=cnext['B'],'prefix Kmax')
 item={'L':L,'q_min':qmin,'K':K,'base':b,'coupled':c,'prefix_max_K':Kmax,'prefix_bound':cmax,'next_prefix_bound':cnext,'weights_sum':sum(weights[p] for p in Q),'Q':Q}
 results.append(item);print(json.dumps(item),flush=True);out.write_text(json.dumps(results,indent=2)+'\n')
