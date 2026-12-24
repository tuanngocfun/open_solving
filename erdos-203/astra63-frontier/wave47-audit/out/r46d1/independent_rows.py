from fractions import Fraction as F
from pathlib import Path
from math import gcd,isqrt
from functools import lru_cache
import json
S=Path('../../src/w46/W46_S1_census_5m_6m')
def need(cond,msg):
 if not cond:raise RuntimeError(msg)
@lru_cache(None)
def ds(n):
 return sorted({r for i in range(1,isqrt(n)+1) if n%i==0 for r in (i,n//i)})
@lru_cache(None)
def prime_divs(n):
 out=[]
 for d in range(2,isqrt(n)+1):
  if n%d==0:
   out.append(d)
   while n%d==0:n//=d
 if n>1:out.append(n)
 return out
def strip(n,m):
 while (g:=gcd(n,m))>1:n//=g
 return n
P=[p for p in range(5,1001) if all(p%d for d in range(2,isqrt(p)+1))]
PE={}
for p in P:
 # Find a primitive root; normalize logs to order.
 for a in range(2,p):
  if all(pow(a,(p-1)//q,p)!=1 for q in prime_divs(p-1)):break
 logs={pow(a,i,p):i for i in range(p-1)}
 x,y=logs[2],logs[3]
 g=gcd(p-1,gcd(x,y));PE[p]=((p-1)//g,x//g,y//g)
gcds={int(a):int(b,16) for a,b in (x.split() for x in (S/'gcds_5m_6m_all.txt').read_text().splitlines())}
sdat={int(x.split()[0]):F(x.split()[1]) for x in (S/'exact_s_known_5m_6m_ge95.tsv').read_text().splitlines()}
cnt=dict((int(a),int(b)) for a,b in (x.split() for x in Path('count_e.tsv').read_text().splitlines()))
truth={int(x.split()[0]) for x in Path('census_ge95.tsv').read_text().splitlines()}
need(set(gcds)==truth==set(sdat),'census key mismatch')
rows={r['L']:r for r in map(json.loads,(S/'ff_5m_6m_all.jsonl').read_text().splitlines())}
need(set(rows)==truth,'ff key mismatch')
nedge=nres=0
for L,r in rows.items():
 G=gcds[L]; divisors=ds(L)
 need(sdat[L]==sum((F(cnt.get(e,0),e) for e in divisors),F(0)),f'S-known {L}')
 need(gcd(G,6)==1 and pow(2,L,G)==1 and pow(3,L,G)==1,f'GCD congruence {L}')
 known={p:vals[0] for p,vals in PE.items() if not L%vals[0]}
 need(known==dict(r['known_rows']),f'known rows {L}')
 # Hunter tree edges: independent congruence map and acyclic edge graph.
 par={p:p for p in known}
 def root(p):
  while par[p]!=p:p=par[p]
  return p
 h=sum((F(1,e) for e in known.values()),F(0))
 for p,q,w in r['known_edges']:
  E,u,v=PE[p];D,x,y=PE[q]
  idx=gcd(gcd(gcd(E*D,E*x,E*y),D*u,D*v),u*y-v*x)
  need(idx==1 and F(w)==F(1,E*D),f'wrong intersection density L={L}, p={p},q={q}')
  need(root(p)!=root(q),f'cycle {L}')
  par[root(p)]=root(q);h-=F(w);nedge+=1
 core=r['core']
 # Core union maximum is precomputed, not independently certified here.
 if len(core)<=1:need(h==F(r['known_upper']),f'known upper {L}')
 else:
  core_sum=sum((F(1,known[p]) for p in core),F(0))
  implied=F(r['known_upper'])-(h-core_sum)
  need(0<=implied<=core_sum,f'core arithmetic range {L}')
 h=F(r['known_upper'])
 g_d={d:gcd(G,gcd(pow(2,d,G)-1,pow(3,d,G)-1)) for d in divisors}
 recs={z['e']:z for z in r['residual']}
 need(len(recs)==r['residual_orders'],f'residual order count {L}')
 subtotal=F(0)
 for e in divisors:
  pe=g_d[e]
  for q in prime_divs(e):pe=strip(pe,g_d[e//q])
  for p,d in known.items():
   if e==d:pe=strip(pe,p)
  step=e if e%2==0 else 2*e
  minp=1+step*((1000-1)//step+1)
  if e not in recs:
   need(pe<minp,f'missing residual with possible prime {L}, {e}')
   continue
  z=recs[e];need(pe==int(z['primitive_residue_hex'],16),f'residue mismatch {L} {e}')
  up=sum((k*F(w) for p,k,w,pr in z['weights']),F(0))
  raw=sum((F(k,e) for p,k,w,pr in z['weights']),F(0))
  need(up==F(z['upper']) and raw==F(z['raw']),f'wrong residual arithmetic {L} {e}')
  nres+=1
  subtotal+=up
 u=h+subtotal
 need(u==F(r['upper']) and 1-u==F(r['deficit']) and u<1,f'wrong final sum {L}')
print('PASS 1143 records: exact threshold membership and S-known sums, supplied G common-divisor status, all known rows p<=1000,',nedge,'surjective Hunter edges, acyclic graph,',nres,'residue & residual sum checks')
print('CORE UNION AND CAP VALIDITY NOT CERTIFIED: direction-specific residual candidate classification and integer product capacity not tested; full G equality sampled separately.')
