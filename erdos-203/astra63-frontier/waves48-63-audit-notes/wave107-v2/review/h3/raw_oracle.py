import itertools
for m in (3,9):
 q=13; a=b=11;c=d=10
 B=set(range(2,q));pos=0;count=0; minimum=q
 for A in itertools.combinations(range(q),a):
  pairs=[((x+y)%q,(x+m*y)%q) for x in A for y in B]
  for D in itertools.combinations(range(q),d):
   DS=set(D)
   C={s for s,t in pairs if t not in DS}
   count+=1;pos+=len(C)<=c;minimum=min(minimum,len(C))
 if (count,pos,minimum)!=(22308,0,11):raise RuntimeError((count,pos,minimum))
 print('Row48 raw independent',m,count,pos,minimum)
