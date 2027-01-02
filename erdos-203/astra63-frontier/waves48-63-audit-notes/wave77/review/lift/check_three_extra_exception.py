#!/usr/bin/env python3
"""Complete the fixed-projection 3-extra test for two q17 exceptional orbits."""
from check_lift_independent import *
def main():
 base=Path(sys.argv[1]);groups=parse(base);extra_total=0
 for key,C in sorted(groups.items()):
  q,m,*_=key
  if q!=17:continue
  L=set(C)
  while L:
   S=min(L);L-=orbit(S,q)
   # Since fewer than three impossible in every orbit, every <=3 extra lift
   # must duplicate exactly three different original strictly hit slots.
   lb,_=strictbound(q,m,S,2);need(lb==3,'lower bound')
   gg=abrows(q,m,S)
   tri=[ss for ss in combinations(gg,3) if consistent(gg,set(ss),q)]
   if not tri:continue
   extra_total+=1
   print('EXCEPTION',key,'base',S,'strict_relaxation_subsets',len(tri),flush=True)
   found=[]
   for ss in tri:
    res=exact(q,m,S,ss)
    if res is not None:
     mp,T=res;need(sum(map(len,T))-sum(map(len,S))==3,'wrong actual cardinality');found.append((ss,mp,T))
   print('EXACT_3_results',len(found),'witness',found[:1],flush=True)
 need(extra_total==2,'wrong exception count')
 print('PASS exact 3-extra test of both exceptions')
if __name__=='__main__':main()
