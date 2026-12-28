#!/usr/bin/env python3
"""Classify feasibility with exactly four extra elements for all 42 historical orbits.
Assumes the separate check_lift_independent.py + check_three_extra_exception.py
proof that 0..3 extras are impossible. Enumerates multiset candidates only if
their strict slot deletion relaxation is consistent.
"""
from check_lift_independent import *
def main():
 base=Path(sys.argv[1]);groups=parse(base);result=Counter()
 for key,C in sorted(groups.items()):
  q,m,*_=key
  if q not in (17,19):continue
  L=set(C);dist=Counter();nrep=0
  while L:
   S=min(L);L-=orbit(S,q);nrep+=1
   gg=abrows(q,m,S)
   # Extra elements only on C/D slots. For any exact assignment deleting
   # all strict rows whose C/D base slot is inflated must yield consistency.
   keys=[(j,v) for j in (2,3)for v in S[j]];saved={}
   tested=0;feasible=0;found=None
   for es in combinations_with_replacement(keys,4):
    slots=frozenset(set(es)&gg.keys())
    if len(slots)<3:continue
    if slots not in saved:saved[slots]=consistent(gg,slots,q)
    if not saved[slots]:continue
    tested+=1;res=exact(q,m,S,es)
    if res:
     mp,T=res;need(sum(map(len,T))-sum(map(len,S))==4,'wrong cardinality')
     feasible+=1;found=(es,mp,T);break
   outcome='min4' if found else 'min>=5'
   dist[outcome]+=1
   print('ORBIT4',key,nrep,outcome,'relax_sets',len(saved),'exact_tests',tested,'base',S,'witness',found,flush=True)
  result.update(dist);print('FAMILY4',key,'summary',dict(dist),flush=True)
 need(sum(result.values())==42,'orbit count')
 print('PASS all 42 orbit minima classified through 4:',dict(result),flush=True)
if __name__=='__main__':main()
