import json
from math import gcd,lcm
from fractions import Fraction
from overlap import primes300
def factors(n):
 f=[];d=2
 while d*d<=n:
  if n%d==0:
   f.append(d)
   while n%d==0: n//=d
  d+=1
 if n>1:f.append(n)
 return f
def vp(n,p):
 k=1
 while n%p==0:k*=p;n//=p
 return k
def peel(M,ledger=None):
 rem=dict((p,e) for p,e in (primes300() if ledger is None else ledger) if e<=M)
 initial=len(rem); steps=[]
 while rem:
  options=[]
  for q in sorted(set(q for e in rem.values() for q in factors(e))):
   affected={p:e for p,e in rem.items() if e%q==0}
   mass=sum(Fraction(1,vp(e,q)) for e in affected.values())
   if mass<1:options.append((len(affected),q,mass,affected))
  if not options:break
  _,q,mass,a=max(options,key=lambda v:(v[0],-v[1]))
  steps.append({'q':q,'sum':str(mass),'removed':a})
  for p in a:del rem[p]
 return {'M':M,'initial':initial,'steps':steps,'remaining':rem,'remaining_sum':str(sum(Fraction(1,e) for e in rem.values())),'sum_strict':sum(Fraction(1,e) for e in rem.values())<1,'period':lcm(*rem.values())}
if __name__=='__main__':
 rows=[peel(M) for M in [119,120,126,140,160,180,200,209,210,240,300]]
 print('\n'.join(f'{x["M"]}: {x["initial"]} -> {len(x["remaining"])}; sum={x["remaining_sum"]} strict={x["sum_strict"]} period={x["period"]}' for x in rows))
 open('peel.json','w').write(json.dumps(rows,indent=2)+'\n')
