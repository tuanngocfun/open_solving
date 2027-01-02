"""Certificate verifier for the three top W85 block-overlap candidates.
Run direct_gcd.cpp first (full-power, no modular reduction). Independent
small-prime stripping, exact subgroup image, and residual divisor-bin caps.
"""
import argparse,json,hashlib,math
from pathlib import Path
from fractions import Fraction as F
from functools import reduce
LIMIT=22_000_000
IDS=[10339560,10173240,10852380]
def require(b,msg):
 if not b: raise ValueError(msg)
def prime_factors(n):
 out=[]
 for d in range(2,math.isqrt(n)+1):
  if d*d>n:break
  if n%d==0:
   out.append(d)
   while n%d==0:n//=d
 if n>1:out.append(n)
 return out
def divs(n):
 return sorted({d for i in range(1,math.isqrt(n)+1) if n%i==0 for d in (i,n//i)})
def order(p,L):
 require(pow(2,L,p)==pow(3,L,p)==1,('not divisor',p,L))
 d=L
 for t in prime_factors(L):
  while d%t==0 and pow(2,d//t,p)==pow(3,d//t,p)==1:d//=t
 return d
def image_size(ps):
 ident=tuple(1 for _ in ps); H={ident}
 a=tuple(2%p for p in ps)
 while a!=ident:
  H.add(a);a=tuple(x*2%p for x,p in zip(a,ps))
 a=tuple(3%p for p in ps); k=1
 while a not in H:
  a=tuple(x*3%p for x,p in zip(a,ps)); k+=1
 return len(H)*k
def ap_cap(B,e):
 step=math.lcm(2,e)
 # smallest integer strictly > LIMIT congruent to 1 mod step
 t=(LIMIT-1)//step+1
 p=t*step+1
 prod=1;c=0
 while prod*p<=B:
  prod*=p;p+=step;c+=1
 return c
def main():
 a=argparse.ArgumentParser();a.add_argument('--repo',type=Path,required=True);a.add_argument('--t02',type=Path,required=True);a.add_argument('--gcd',type=Path,required=True);a.add_argument('--out',type=Path,required=True);x=a.parse_args()
 base=x.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
 inputs=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
 periods={}
 for s in (17,18,19):
  for L in map(int,(inputs/f's{s}_ge100.txt').read_text().split()):
   require(L not in periods,'duplicate');periods[L]=s
 require(len(periods)==557,'population')
 prior=json.loads((base/'wave84/review/ge100/independent.json').read_text())
 prior_ids={z['L'] for z in prior['certified_rows']+prior['promoted_full_G']}
 prior_ids.update(z['L'] for z in prior['next10'])
 require(len(prior_ids)==35 and not set(IDS)&prior_ids,'prior disjoint')
 fixtures={z['L']:z for z in json.loads(x.t02.read_text())['checks']['part_b_disjoint_blocks']['flipped_targets']}
 G={int(L):int(g,16) for L,g in (z.split() for z in x.gcd.read_text().splitlines())}
 require(set(G)==set(IDS),'GCD IDs')
 sieve=bytearray(b'\x01')*(LIMIT+1);sieve[:2]=b'\x00\x00'
 for p in range(2,math.isqrt(LIMIT)+1):
  if sieve[p]:sieve[p*p::p]=b'\x00'*((LIMIT-p*p)//p+1)
 primes=[p for p,v in enumerate(sieve) if v and p>=5]
 rows=[]
 for L in IDS:
  g=G[L];require(g>0,'GCD sign');R=g; pe=[];prod=1
  for p in primes:
   if R%p:continue
   v=0
   while R%p==0:R//=p;v+=1
   e=order(p,L);pe.append((p,e,v));prod*=p**v
  require(prod*R==g,'factor product')
  by={p:e for p,e,v in pe}
  src=fixtures[L];require(src['shard']==periods[L],'shard')
  additive=sum((F(1,e) for e in by.values()),F(0));require(additive==F(src['mass']),'mass mismatch')
  used=set();savings=F(0);blocks=[]
  for b in src['witness_blocks']:
   ps=b['primes'];es=b['orders'];require(len(ps)==len(set(ps))==len(es)==b['size'],'bad size')
   require(not used.intersection(ps) and [by[p] for p in ps]==es,'disjoint/orders')
   used.update(ps);im=image_size(ps);require(im==math.prod(es),'CRT not full')
   s=sum((F(1,e) for e in es),F(0))-(1-math.prod(F(e-1,e) for e in es));require(s==F(b['saving']),'saving mismatch');savings+=s
   blocks.append(dict(primes=ps,orders=es,subgroup_size=im,saving=str(s)))
  known=additive-savings;require(known==F(src['block_net']),'net mismatch')
  remaining=R; bins=[];tail=F(0);bp=1
  for d in divs(L):
   if remaining==1:break
   B=math.gcd(remaining,pow(2,d,remaining)-1,pow(3,d,remaining)-1)
   if B>1:
    c=ap_cap(B,d);require(c>0,'nonempty cap')
    bins.append(dict(e=d,product=B,distinct_prime_cap=c,mass_cap=str(F(c,d))))
    tail+=F(c,d);remaining//=B;bp*=B
  require(remaining==1 and bp==R,'unallocated residual')
  # Every p in R is > LIMIT > L, hence p does not divide L and lifting
  # preserves its valuation from joint order through L. Ascending divisor
  # order places the entire prime power in the first qualifying divisor bin.
  require(L<LIMIT,'valuation assumption')
  bound=known+tail
  rows.append(dict(L=L,shard=periods[L],gcd_bits=g.bit_length(),gcd_hex=hex(g),gcd_sha256=hashlib.sha256(hex(g).encode()).hexdigest(),known_factors=[list(y) for y in pe],residual=R,blocks=blocks,additive=str(additive),savings=str(savings),known_bound=str(known),bins=bins,tail_bound=str(tail),bound=str(bound),excluded=bound<1))
  print(L,'known',known,'R',R,'tail',tail,'bound',bound,bound<1,flush=True)
 n=sum(z['excluded'] for z in rows)
 x.out.write_text(json.dumps(dict(status='PASS',new_excluded=n,cumulative_excluded=len(prior_ids)+n,remaining_public=557-len(prior_ids)-n,rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
