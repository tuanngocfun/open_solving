"""Independent all-index pure-period verifier. Run after fresh gcd_replay.cpp."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import gcd,isqrt,lcm,prod
import json
P=Path(__file__).resolve().parent
def ck(c,m):
 if not c:raise RuntimeError(m)
@lru_cache(None)
def prime(n):
 if n==2:return True
 return n>2 and n%2!=0 and all(n%d!=0 for d in range(3,isqrt(n)+1,2))
@lru_cache(None)
def pf(n):
 ret=[]
 for d in range(2,isqrt(n)+1):
  if n%d==0:
   ret.append(d)
   while n%d==0:n//=d
  if d*d>n:break
 if n>1:ret.append(n)
 return tuple(ret)
@lru_cache(None)
def normal(p,e,r):
 # The r-primary projected image has order r. Find its projective KERNEL point:
 # the unique projective point (1,y) or (0,1) satisfying a*b^y=1.
 a,b=pow(2,e//r,p),pow(3,e//r,p)
 ck(a!=1 or b!=1,'nonzero projected row')
 if b==1:return (0,1)
 val=a
 for y in range(r):
  if val==1:return (1,y)
  val=val*b%p
 raise RuntimeError('no kernel direction')
@lru_cache(None)
def indep(p,e,q,f):
 return all(normal(p,e,r)!=normal(q,f,r) for r in pf(gcd(e,f)))
@lru_cache(None)
def core_max(core):
 M=lcm(*(e for p,e in core if p!=23)); ck(M%11!=0,'factor 11 CRT')
 ck((23,11) in core and indep(5,4,7,6),'root')
 # Direct residue-powered cell classification; use bit-sum for mask construction.
 def rowmasks(p,e):
  a=[pow(2,x,p) for x in range(M)]
  b=[pow(3,y,p) for y in range(M)]
  vals={}
  for i in range(M):
   for j in range(M):
    vals.setdefault(a[i]*b[j]%p,[]).append(i*M+j)
  ck(len(vals)==e,'core coset count')
  out={}
  for r,xs in vals.items():
   b=bytearray((M*M+7)//8)
   for x in xs:b[x//8]|=1<<(x%8)
   out[r]=int.from_bytes(b,'little')
  return out
 masks={p:rowmasks(p,e) for p,e in core if p!=23}
 root=masks[5][1]|masks[7][1]; best=0; cnt=0
 for z in product(*(tuple(masks[p].values()) for p,e in core if p not in (5,7,23))):
  union=root
  for x in z:union|=x
  best=max(best,union.bit_count());cnt+=1
 return 1-(1-F(best,M*M))*F(10,11),M,best,cnt

def main():
 files=[json.loads(l) for l in (P.parent/'results.jsonl').read_text().splitlines()]
 targets=[int(x) for x in (P.parent/'targets.txt').read_text().splitlines()]
 expected=sorted({360360*k for k in range(4,12)}|{166320*k for k in (7,8,9,10,11,12,14,15,16,18,21,24)}|{277200*k for k in (4,5,6,7,8,9,10,12,14)})
 ck(len(expected)==27 and [x['L'] for x in files]==targets==expected,'target identities')
 gs={int(a):int(b,16) for a,b in map(str.split,(P/'gcd_replay.txt').read_text().splitlines())};ck(len(gs)==27 and set(gs)==set(expected),'GCD identities')
 for d in files:
  L=d['L'];g=gs[L];ck(int(d['gcd_hex'],16)==g,'fresh GCD')
  factors={int(p):k for p,k in d['factorization'].items()}
  ck(all(prime(p) and isinstance(k,int) and k>0 for p,k in factors.items()),'prime and exponents')
  ck(prod(p**k for p,k in factors.items())==g and d['cofactor']==1,'factor product')
  rows=dict(d['rows']);ck(len(rows)==d['n']==len(d['rows']) and set(rows)==set(factors)-{2,3},'row ids')
  for p,e in rows.items():
   ck(e>0 and L%e==0 and (p-1)%e==0,'order divides')
   ck(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in pf(e)),'minimal order')
  ck(max(rows)==d['max_prime'] and max(rows.values())==d['max_order'],'maxima')
  core=tuple(tuple(x) for x in d['core']);C={p for p,e in core}
  ck(len(core)==len(C) and all(rows[p]==e for p,e in core),'core ids')
  cv,M,best,cnt=core_max(core);ck(cv==F(d['core_cv']) and [M,best,cnt]==[d['core_info'][k] for k in ('M','best','n_offsets')],'core exact')
  # Contract anchors to single vertex 0. Check edges through graph BFS: all
  # components are trees; explicitly assign each child once and mass debit.
  graph={0:[]}|{p:[] for p in rows if p not in C}
  weights=F(0)
  for p,q,w in d['edges']:
   ck(p!=q and p in rows and q in rows and indep(p,rows[p],q,rows[q]),'independent pair')
   w=F(w);ck(w==F(1,rows[p]*rows[q]),'exact intersection')
   a=0 if p in C else p;b=0 if q in C else q
   ck(a!=b and b not in [v for v,z in graph[a]],'no repeated edges')
   graph[a].append((b,w));graph[b].append((a,w))
   weights+=w
  seen=set();actual=F(0)
  for root in graph:
   if root in seen:continue
   todo=[(root,None)];seen.add(root)
   while todo:
    a,parent=todo.pop()
    for b,w in graph[a]:
     if b==parent:continue
     ck(b not in seen,'cycle')
     seen.add(b);actual+=w;todo.append((b,a))
  ck(actual==weights==F(d['attach_gain']),'forest weight')
  raw=sum(F(1,e) for e in rows.values());upper=raw-sum(F(1,e) for p,e in core)+cv-weights
  ck(raw==F(d['raw']) and upper==F(d['upper']) and 1-upper==F(d['deficit']) and upper<1,'exact bound')
  print(json.dumps(dict(L=L,n=len(rows),upper=str(upper),deficit=str(1-upper),core_n=len(core),core_cells=best,assignments=cnt)),flush=True)
 print('PASS all 27 explicit all-index pure period exclusions')
if __name__=='__main__':main()
