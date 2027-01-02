#!/usr/bin/env python3
"""Independent lift audit: exhaustive slot subsets and highest-pivot digit equations."""
from itertools import product,combinations,combinations_with_replacement
from collections import defaultdict,Counter
from math import comb
from pathlib import Path
import ast,json,re,sys
def need(c,msg):
 if not c: raise ValueError(msg)
def cov(S,m,Q):return all((a+b)%Q in S[2] or (a+m*b)%Q in S[3] for a,b in product(*S[:2]))
def normalize(S):return tuple(tuple(sorted(s)) for s in S)
def orbit(S,q):return {normalize([{u*z%q for z in s} for s in S])for u in range(1,q)}
def parse(base):
 groups=defaultdict(set);total=0
 for line in (base/'wave67/review/derived-h3/small_geometry.log').read_text().splitlines():
  if not line.startswith('cover '):continue
  q,m,a,b,c,d,*bits=map(int,line.split()[1:]);need(len(bits)==4,'bad row')
  S=tuple(tuple(i for i in range(q) if v>>i&1) for v in bits)
  need(tuple(map(len,S))==(a,b,c,d) and cov(S,m,q),'bad cover');need(sum(1<<i for i in S[0])==bits[0] and all(sum(1<<i for i in s)==v for s,v in zip(S,bits)),'overflow bits')
  key=(q,m,a,b,c,d);need(S not in groups[key],'duplicate cover');groups[key].add(S);total+=1
 need(total==552 and len(groups)==5,'bad legacy counts')
 return groups
def parse_splits(base):
 rows={}
 for line in (base/'wave76/review/rank/m2-split-survivors.log').read_text().splitlines():
  if 'distinct_split_covers' not in line:continue
  shape,rest=line.split(') ',1);shape=ast.literal_eval(shape+')');q,m=map(int,rest.split()[:2]);n=int(rest.split('distinct_split_covers ')[1].split()[0]);S=normalize(ast.literal_eval(rest.split(' example ')[1])[0])
  need(tuple(map(len,S))==shape and all(len(set(s))==len(s) for s in S) and cov(S,m,q),'bad split cover')
  k=(q,m,*shape);need(k not in rows,'duplicate split');rows[k]=(n,S)
 need(len(rows)==10 and sum(n for n,S in rows.values())==245,'bad split result counts');return rows
def aug(B,rr,q):
 d={i:v%q for i,v in rr[0].items() if v%q}; h=rr[1]%q
 while d:
  k=max(d)
  if k not in B:
   inv=pow(d[k],-1,q)
   return B|{k:({i:v*inv%q for i,v in d.items()},h*inv%q)}
  s=d[k];r,b=B[k];h=(h-s*b)%q
  for i,v in r.items():
   w=(d.get(i,0)-s*v)%q
   if w:d[i]=w
   else:d.pop(i,None)
 return B if not h else None
def solve(B,n,q):
 z=[0]*n
 for k,(r,b) in sorted(B.items()):z[k]=(b-sum(v*z[i] for i,v in r.items() if i!=k))%q
 return z
def abrows(q,m,S):
 A,B,C,D=S;ind={(j,z):i for i,(j,z) in enumerate((j,z) for j in (0,1) for z in S[j])};h=len(ind);out=defaultdict(list)
 for a,b in product(A,B):
  hits=[(j,s,k) for j,s,k in ((2,a+b,1),(3,a+m*b,m))if s%q in S[j]]
  need(hits,'base cover')
  if len(hits)!=1:continue
  j,s,k=hits[0];r={ind[0,a]:1,ind[1,b]:k}
  if j==3:r[h]=b
  out[j,s%q].append((r,-(s//q)))
 # eliminate each unconstrained output digit by subtracting the first row in its slot.
 diff={}
 for slot,rows in out.items():
  a,b=rows[0];outrows=[]
  for r,c in rows[1:]:
   v=dict(r)
   for i,x in a.items():v[i]=v.get(i,0)-x
   outrows.append((v,c-b))
  diff[slot]=outrows
 return diff
def consistent(groups,skip,q):
 B={}
 for slot,rr in groups.items():
  if slot in skip:continue
  for r in rr:
   B=aug(B,r,q)
   if B is None:return False
 return True
def strictbound(q,m,S,maxk):
 groups=abrows(q,m,S);keys=tuple(groups);trials=0
 for n in range(maxk+1):
  for ss in combinations(keys,n):
   trials+=1
   if consistent(groups,set(ss),q):return n,trials
 return maxk+1,trials
def exact(q,m,S,extra):
 # actual disjunction: each matching lift digit is an option; use highest pivot and smallest-option-first.
 cols={};n=0
 for j,part in enumerate(S):
  for z in part:cols[j,z]=[n];n+=1
 for key in extra:cols[key].append(n);n+=1
 h=n;n+=1;opts=[]
 for a,b in product(*S[:2]):
  terms=[]
  for j,s,k in ((2,a+b,1),(3,a+m*b,m)):
   for i in cols.get((j,s%q),[]):
    r={cols[0,a][0]:1,cols[1,b][0]:k,i:-1}
    if j==3:r[h]=b
    terms.append((r,-(s//q)))
  need(terms,'base cover');opts.append(terms)
 opts.sort(key=len)
 def go(B,i):
  if i==len(opts):return B
  for rr in opts[i]:
   nb=aug(B,rr,q)
   if nb is not None:
    ans=go(nb,i+1)
    if ans is not None:return ans
  return None
 B=go({},0)
 if B is None:return None
 z=solve(B,n,q);T=[set() for _ in S]
 for (j,v),cc in cols.items():T[j].update(v+q*z[i] for i in cc)
 mp=m+q*z[h];need(cov(T,mp,q*q) and normalize([{v%q for v in t}for t in T])==S,'invalid lift')
 return mp,normalize(T)
def main():
 base=Path(sys.argv[1]);groups=parse(base);splits=parse_splits(base);total_reps=0;total_cov=0
 for key,C in sorted(groups.items()):
  q,m,*_=key;left=set(C);dist=Counter();trials=0
  if q==13:continue
  while left:
   S=min(left);O=orbit(S,q);need(O<=C,'incomplete dilation orbit');left-=O
   lb,t=strictbound(q,m,S,3);need(lb>=3,'strict bound below three');dist[lb]+=1;trials+=t
  n=sum(dist.values());total_reps+=n;total_cov+=len(C)
  print('STRICT_EXHAUST',key,'covers',len(C),'orbits',n,'LB_capped4',dict(dist),'slot_tests',trials,flush=True)
 need(total_reps==42 and total_cov==546,'unexpected historical totals')
 for key,(count,S) in splits.items():
  q,m,*shape=key
  if (q,m) not in {(13,7),(13,3),(23,2),(17,5)}:
   lb,n=strictbound(q,m,S,3);print('SPLIT_STRICT',key,lb,n,flush=True);continue
  keys=[(j,v)for j in (2,3)for v in S[j]];counts=[];witness=None
  for r in range(3):
   visited=0
   for es in combinations_with_replacement(keys,r):
    visited+=1;sol=exact(q,m,S,es)
    if sol is not None:
     witness=sol;break
   counts.append(visited)
   if witness:break
   need(visited==comb(len(keys)+r-1,r),'incomplete lower bound')
  need(witness is not None,'missing positive lift');mp,T=witness;need(sum(map(len,T))-sum(shape)==r,'duplicate digit in min witness')
  need(r==(1 if q in (17,23) else 2),'unexpected min')
  print('SPLIT_MIN',key,'min',r,'tests_by_r',counts,'m_prime',mp,'lift',T,flush=True)
 print('PASS independent strict bounds and four witness minima')
if __name__=='__main__':main()
