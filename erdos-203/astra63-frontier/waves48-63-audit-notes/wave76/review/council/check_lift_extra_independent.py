#!/usr/bin/env python3
"""Independent exact modular digit linear elimination and explicit lift check."""
import itertools as it, sys
from pathlib import Path
from math import comb,gcd
from fractions import Fraction as F
from collections import Counter
q=13; Q=q*q; m=2
S=((1,2,11,12),(0,1,2,3,4,5,8,9,10,11,12),(0,1,2,6,7,11,12),(4,5,6,7,8,9))
W=({2,24,92,103},{10,21,43,66,77,100,122,133,145,156,167},{0,11,12,45,67,79,90,102,124,157,158},{9,20,44,99,123,134})
def need(test,msg):
 if not test:raise ValueError(msg)
def cover(A,B,C,D,m,mod):return all((x+y)%mod in C or (x+m*y)%mod in D for x in A for y in B)
def parse(path):
 rows=[]
 for ln in Path(path).read_text().splitlines():
  if not ln.startswith('cover '):continue
  v=list(map(int,ln.split()[1:]))
  if v[:6]!=[13,2,4,11,7,6]:continue
  need(len(v)==10,'record shape');rows.append(tuple(tuple(i for i in range(q) if a&(1<<i)) for a in v[6:]))
 orbit={tuple(tuple(sorted(u*x%q for x in s)) for s in S) for u in range(1,q)}
 need(len(rows)==len(set(rows))==len(orbit)==6 and set(rows)==orbit,'cover orbit')
 need(all(cover(*s,m,q) for s in rows),'base cover')
 return rows

def feasible(extras):
 # Each original residue has its own column, each extra occurrence an independent digit.
 n=0; columns={}
 for j,s in enumerate(S):
  for x in s:columns[j,x]=[n];n+=1
 for key in extras:columns[key].append(n);n+=1
 h=n;n+=1
 def equation(x,y,j,z,col):
  r=[0]*(n+1);r[columns[0,x][0]]=1; r[columns[1,y][0]]=1 if j==2 else 2
  r[col]=-1
  if j==3:r[h]=y
  r[-1]=-(z//q)
  return tuple(v%q for v in r)
 opts=[]
 for x,y in it.product(S[0],S[1]):
  terms=[]
  for j,z in [(2,x+y),(3,x+2*y)]:
   for col in columns.get((j,z%q),[]):terms.append(equation(x,y,j,z,col))
  need(terms,'empty disjunction');opts.append(terms)
 opts.sort(key=len)
 # Highest-column pivot and full dense row arithmetic, unlike upstream sparse lowest pivot.
 def augment(B,row):
  r=list(row)
  for k in range(n-1,-1,-1):
   if not r[k]:continue
   if k in B:
    a=r[k];t=B[k];r=[(x-a*y)%q for x,y in zip(r,t)]
   else:
    inv=pow(r[k],-1,q);return B|{k:tuple(v*inv%q for v in r)}
  return B if r[-1]==0 else None
 def go(B,i):
  if i==len(opts):return True
  for t in opts[i]:
   b=augment(B,t)
   if b is not None and go(b,i+1): return True
  return False
 return go({},0)

def main():
 parse(sys.argv[1]);print('Independent check all six base covers equal one dilation orbit')
 need(tuple(tuple(sorted({x%q for x in w})) for w in W)==S,'exact projections')
 need(tuple(map(len,W))==(4,11,11,6) and cover(*W,m,Q),'direct four-extra witness')
 print('Direct witness: 44/44 pairs, same projections, cardinalities (4,11,11,6), m=2')
 keys=[(j,z) for j in (2,3) for z in S[j]]
 for r in range(4):
  count=0
  for es in it.combinations_with_replacement(keys,r):
   need(not feasible(es),f'feasible below four: {es}');count+=1
  need(count==comb(len(keys)+r-1,r),'count')
  print(f'PASS {count} multisets of {r} extra slots infeasible',flush=True)
 # M6's proposed relaxed feasible multiset cannot satisfy every maximal-power cofactor count.
 ks=[2,42,47]+[60]*8+[64]*2+[66]*3+[67]*753
 need(len(ks)==769 and sum(F(1,k) for k in ks)==F(465312669,38795680),'M6 charge')
 defects={}
 for p in (2,3,5,7,11,47,67):
  maxpow=1
  while any(k%(maxpow*p)==0 for k in ks):maxpow*=p
  count=sum(k%maxpow==0 for k in ks)
  if count<p:defects[p]=count
 need(defects=={7:1,11:3,47:1},'M6 defects')
 print('PASS M6 relaxed charge; omitted cofactor count failures:',defects)
 print('PASS full independent council scope check')
if __name__=='__main__':main()
