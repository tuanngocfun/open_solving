#!/usr/bin/env python3
"""Deterministic integer replay, no SciPy or bare asserts."""
from repair import get,obs
from fractions import Fraction
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

def need(c,msg):
 if not c: raise RuntimeError(msg)

def verify(row):
 L,q1,q2=row['L'],row['q1'],row['q2']
 c,a,b,d=get(L,q1,q2)
 base=sum((Fraction(1,e) for p,e in c[0,0]),Fraction())
 need(base<1 and str(base)==row['base'],'base')
 need([len(c[0,0]),len(c[1,0]),len(c[0,1]),len(c[1,1])]==row['partition'],'partition')
 need(Counter(a)==Counter({int(k):v for k,v in row['hist_q1'].items()}),'hist1')
 need(Counter(b)==Counter({int(k):v for k,v in row['hist_q2'].items()}),'hist2')
 need([list(x) for x in d]==row['mixed'],'mixed')
 dual=row['dual']; den=dual['den'];weights=dual['weights']
 edges=[(i,j) for i in range(len(d)) for j in range(i+1,len(d)) if d[i][0]!=d[j][0]]
 need(type(den) is int and den>0,'den')
 need(len(weights)==len(edges) and [list(x) for x in edges]==dual['edges'],'edge')
 need(all(type(w) is int and w>=0 for w in weights),'weight')
 W=sum(weights);u=W//den
 need(str(Fraction(W,den))==dual['certificate_total'],'certificate sum')
 count=0
 mindeg=len(d)+1;minpairs=len(edges)+1
 for r in range(len(d)+1):
  for sub in combinations(range(len(d)),r):
   if obs(q2,Counter(b+[d[i][1] for i in sub])):continue
   S=set(sub);co=sum(w for w,(i,j) in zip(weights,edges) if i in S and j in S)
   need(co>=den,'uncovered eligible subset: '+str(sub))
   count+=1;mindeg=min(mindeg,r)
   minpairs=min(minpairs,sum(i in S and j in S for i,j in edges))
 need((count,mindeg,minpairs)==(row['eligible'],row['rmin'],row['fmin']),'eligibility')
 need(count>0 and minpairs>0,'nonempty')
 u=min(u,len(edges)//minpairs)
 need(u==row['u_max'],'u_max')
 aug=[(k,obs(q1,Counter(a+[k]*u))) for k in range(q1+1)]
 need(any(x for k,x in aug),'no augmented obstruction')
 need([[k,x] for k,x in aug]==row['augment'],'augmented row')
 print(f'L={L}, subsets={2**len(d)}, eligible={count}, r_min={mindeg}, f_min={minpairs}, U<={u}, witness={next(x for k,x in aug if x)} PASS',flush=True)

if __name__=='__main__':
 rows=[json.loads(x) for x in Path(__file__).with_name('replay.jsonl').read_text().splitlines()]
 need([x['L'] for x in rows]==[120120,180180,240240,288288,432432,576576],'catalogue coverage')
 for row in rows:verify(row)
