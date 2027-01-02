#!/usr/bin/env python3
from itertools import combinations
from collections import Counter
from classify import matching,cardsets
import json
checks=0;hist={}
for q in (5,7,11):
 c=0
 for m in range(2,q):
  for a,b in combinations(range(1,q),2):
   adj=[[] for _ in range(q)]
   for x in (0,a,b):
    for y in range(2,q):adj[(x+y)%q].append((x+m*y)%q)
   inv,mate,k=matching(adj,q)
   masks=[sum(1<<v for v in row) for row in adj]
   best=2*q;ds=Counter()
   for X in range(1<<q):
    N=0
    for u,mask in enumerate(masks):
     if X>>u&1:N|=mask
    cl=q-X.bit_count();d=N.bit_count()
    if cl+d<best:best=cl+d;ds.clear()
    if cl+d==best:ds[cl]+=1
   if best!=k:raise SystemExit("matching mismatch")
   got,*_=cardsets(adj,inv,mate,q)
   if ds!=got:raise SystemExit("cover widths mismatch")
   if k==q and not ds:raise SystemExit("empty classification")
   checks+=1;c+=1
 hist[q]=c
print(json.dumps({"graphs_verified":checks,"by_prime":hist,"all_match":True}))
