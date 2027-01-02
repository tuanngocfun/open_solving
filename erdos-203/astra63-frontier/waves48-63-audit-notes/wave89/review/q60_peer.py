#!/usr/bin/env python3
"""Exact CRT conditional union bound for four fixed periods with moduli 3,4,5."""
import argparse,importlib.util,itertools,math,json
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
def need(ok,msg):
 if not ok:raise ValueError(msg)
def main():
 ap=argparse.ArgumentParser()
 for x in ('repo','direct','modular','out'):ap.add_argument('--'+x,type=Path,required=True)
 a=ap.parse_args()
 base=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
 spec=importlib.util.spec_from_file_location('prev',base/'wave86/review/direction_extra_a.py');prev=importlib.util.module_from_spec(spec);spec.loader.exec_module(prev)
 targets={10090080,10200960,10533600,10810800}
 G={};R={};vals=defaultdict(dict)
 for line in a.direct.read_text().splitlines():
  t,L,x,*vs=line.split();L=int(L)
  if t=='G':need(L not in G,'duplicate G');G[L]=int(x,16)
  elif t=='R':need(L not in R,'duplicate R');R[L]=int(x,16)
  elif t=='P':need(int(x) not in vals[L],'duplicate p');vals[L][int(x)]=int(vs[0])
  else:raise ValueError('row kind')
 M={int(l):int(h,16) for l,h in (ln.split() for ln in a.modular.read_text().splitlines())}
 need(G==M and set(G)==targets==set(R),'two routes')
 def normal(p,e,g):
  if g==1:return (0,0)
  u=pow(2,e//g,p);v=pow(3,e//g,p)
  for t in (u,v):
   if pow(t,g,p)==1 and all(pow(t,g//q,p)!=1 for q in prev.prime_factors(g)):break
  else:raise ValueError('no unit coefficient')
  aa=[j for j in range(g) if pow(t,j,p)==u];bb=[j for j in range(g) if pow(t,j,p)==v]
  need(len(aa)==len(bb)==1,'unique log')
  return (aa[0],bb[0])
 records=[]
 for L in sorted(targets):
  need(math.prod(p**v for p,v in vals[L].items())*R[L]==G[L],'factor product')
  pe=[]
  for p,v in sorted(vals[L].items()):
   e=prev.exact_order(p,L);need(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),'valuation')
   pe.append((p,e,v))
  bins=prev.partition(R[L],L)
  # over product of retained strips, a compatible event has uniform distribution over q/h possible
  # strip labels where h=gcd(g, det), g=gcd(e,q). Its inflation <= min(h,q/(q-k)).
  moduli=(3,4,5)
  opts=[]
  for q in moduli:
   groups=defaultdict(list)
   ns=[normal(p,e,math.gcd(e,q)) for p,e,v in pe]
   for i,(p,e,v) in enumerate(pe):
    if e%q==0:groups[ns[i]].append(i)
   op=[]
   for n,inds in groups.items():
    inds.sort(key=lambda i:(pe[i][1],pe[i][0]))
    for k in range(1,min(q-1,len(inds))+1):
     s=frozenset(inds[:k]);den=q-k
     fact=[0 if i in s else min(q,den*math.gcd(math.gcd(e,q),n[0]*m[1]-n[1]*m[0])) for i,((p,e,v),m) in enumerate(zip(pe,ns))]
     tails=[min(q,den*math.gcd(q,b['d'])) for b in bins]
     op.append((n,k,s,den,fact,tails))
   opts.append(op)
  best=None
  for x,y,z in itertools.product(*opts):
   den=L*x[3]*y[3]*z[3]
   known=sum((L//e)*f1*f2*f3 for (p,e,v),f1,f2,f3 in zip(pe,x[4],y[4],z[4]))
   tail=sum((L//b['d'])*b['c']*f1*f2*f3 for b,f1,f2,f3 in zip(bins,x[5],y[5],z[5]))
   row=(F(known+tail,den),F(known,den),F(tail,den),x[:2],y[:2],z[:2])
   if best is None or row<best:
    best=row;selected=[[pe[i][0] for i in sorted(t[2])] for t in(x,y,z)]
  r=dict(L=L,gcd_bits=G[L].bit_length(),gcd_hex=hex(G[L]),residual_hex=hex(R[L]),known_count=len(pe),known=pe,bins=bins,bound=str(best[0]),known_bound=str(best[1]),tail=str(best[2]),margin=str(1-best[0]),moduli=moduli,dirs=[best[i][0] for i in (3,4,5)],ks=[best[i][1] for i in (3,4,5)],selected=selected,passed=best[0]<1)
  records.append(r);print(L,best,selected,flush=True)
 a.out.write_text(json.dumps(dict(status='PASS' if all(r['passed'] for r in records) else 'HOLD',rows=records),indent=2)+'\n')
if __name__=='__main__':main()
