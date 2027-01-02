"""Independent recheck of exact GCD, known primes and disjoint Cartesian savings.
Use full-power GMP binary direct_gcd.cpp, no Mersenne reduction. Arithmetic is exact.
For the finite lists, every prime dividing the gcd is checked directly, not assumed.
"""
import argparse,hashlib,json,math,subprocess,tempfile
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
IDS=[10726560,10680120,10698480,10433280,10756800,10999800,10522512,10846800,10555776,10832400]
EXPECTED=list(map(F,['61115113/64359360','123983363/130534800','121949257/128381760','163565407/172149120','20441479/21513600','8716013/9166500','3122933809/3283023744','3714930941/3904848000','15064705/15833664','3093370579/3249720000']))
RES=[75085921,1,26746201,1,1,206796241,25554673,1,54098353,31860001]
def check(b,msg):
 if not b: raise ValueError(msg)
def factors(n):
 t=2; out=[]
 while t*t<=n:
  if n%t==0:
   out.append(t)
   while n%t==0:n//=t
  t+=1
 if n>1:out.append(n)
 return out
def order(p,L):
 check(factors(p)==[p] and p>=5,('not prime',p))
 check(pow(2,L,p)==1 and pow(3,L,p)==1,('not divisor',p,L))
 d=L
 for t in factors(L):
  while d%t==0 and pow(2,d//t,p)==pow(3,d//t,p)==1:d//=t
 return d
def full(p,q,e,f):
 # Compute exact image using 3-cyclic subgroup, then find first power of 2 in it.
 # Reverse source order; if image size equals product, every coset pair overlaps.
 if math.gcd(e,f)==1:return True
 H=set(); a=b=1
 while (a,b) not in H:
  H.add((a,b)); a=a*3%p;b=b*3%q
 a,b=2%p,2%q;k=1
 while (a,b) not in H:
  a=a*2%p;b=b*2%q;k+=1
 return len(H)*k==e*f
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--repo',type=Path,required=True);ap.add_argument('--gcd',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
 a=ap.parse_args(); base=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
 p=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
 shard={}
 for s in [17,18,19]:
  for line in (p/f's{s}_ge100.txt').read_text().splitlines():
   L=int(line);check(L not in shard,'duplicate');shard[L]=s
 check(len(shard)==557,'population')
 prior=json.loads((base/'wave84/review/ge100/independent.json').read_text())
 prior_ids={row['L'] for row in prior['certified_rows']+prior['promoted_full_G']}
 check(len(prior_ids)==25 and not prior_ids.intersection(IDS),'disjoint prior cohort')
 check([row['L'] for row in prior['next10']]==IDS,'prior ranked list')
 check(prior_ids.issubset(shard),'prior ledger')
 gcd={int(L):int(g,16) for L,g in (x.split() for x in a.gcd.read_text().splitlines())}
 check(set(gcd)==set(IDS),'gcd ids')
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'census';subprocess.run(['g++','-std=c++17','-O3',str(base/'wave79/review/finite/census_known_orders.cpp'),'-o',str(exe)],check=True)
  raw=subprocess.check_output([str(exe),'22000000']+list(map(str,sorted(shard))))
 check(hashlib.sha256(raw).hexdigest()=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census hash')
 by=defaultdict(dict)
 for L,p,e in (tuple(map(int,x.split())) for x in raw.decode().splitlines()):
  check(p not in by[L],'duplicate prime');by[L][p]=e
 rows=[]
 for L,R,expected in zip(IDS,RES,EXPECTED):
  g=gcd[L]; residual=g; e_by=by[L]; valuations={}
  for p,e in e_by.items():
   check(order(p,L)==e,('wrong order',p,e,L));v=0
   while residual%p==0:residual//=p;v+=1
   check(v>0,('missing factor',p,L));valuations[p]=v
  check(residual==R,('residual',L,residual,R))
  tail=F(0)
  if R>1:
   check(factors(R)==[R] and R>22000000,('residual cert',R))
   tail=F(1,order(R,L))
   # With a prime residual smaller than the square of the first possible AP candidate,
   # the conservative AP cap can charge at most one prime. Check exact AP product.
   step=math.lcm(tail.denominator,2)
   lower=(22000000//step)*step+1
   if lower<=22000000:lower+=step
   check(lower<=R<lower*(lower+step),('AP cap',R,lower,step))
  # Independent edge classification via reversed generator. Reproduce greedy edge order.
  top=sorted(e_by,key=lambda p:(e_by[p],p))[:16]
  edges=[]
  for i,p in enumerate(top):
   for q in top[i+1:]:
    e,f=e_by[p],e_by[q]
    if full(p,q,e,f):edges.append((F(1,e*f),p,q))
  used=set(); pairs=[]; savings=F(0)
  for w,p,q in sorted(edges,key=lambda x:(-x[0],x[1],x[2])):
   if p in used or q in used:continue
   used.update([p,q]);savings+=w;pairs.append([p,q,str(w)])
  additive=sum((F(1,e) for e in e_by.values()),F(0))
  bound=additive-savings+tail
  check(bound==expected and bound<1,('bound',L,bound,expected))
  rows.append({'L':L,'shard':shard[L],'gcd_bits':g.bit_length(),'gcd_sha256':hashlib.sha256(hex(g).encode()).hexdigest(),'known_count':len(e_by),'known_prime_valuations':sorted(valuations.items()),'residual':R,'residual_order':tail.denominator if tail else None,'matched_pairs':pairs,'additive':str(additive),'savings':str(savings),'tail':str(tail),'bound':str(bound)})
 a.out.write_text(json.dumps({'status':'PASS','rows':rows,'census_occurrences':len(raw.splitlines()),'public_population':len(shard),'prior_count':len(prior_ids),'new_count':len(rows),'cumulative_count':len(prior_ids|set(IDS)),'remaining_count':len(set(shard)-prior_ids-set(IDS))},indent=2)+'\n')
 print('PASS',len(rows))
if __name__=='__main__':main()
