"""Independent normalized local cover census, no matching algorithm imports."""
from itertools import combinations
from math import comb
import json
Q=11
full=(1<<Q)-1
C5mask=[sum(1<<i for i in c) for c in combinations(range(Q),5)]
result={}
for m in range(2,Q):
    counts={"normalized_A_B":0,"balanced":0,"sum_le10":0,"min_total":2*Q,"explicit":None}
    for a in range(2,Q):
        A=(0,1,a)
        for holes in combinations(range(Q),2):
            B=[y for y in range(Q) if y not in holes]
            adjacency=[0]*Q
            for x in A:
                for y in B:
                    adjacency[(x+y)%Q]|=1<<((x+m*y)%Q)
            unions=[0]*(1<<Q)
            for S in range(1,1<<Q):
                bit=S&-S
                unions[S]=unions[S^bit]|adjacency[bit.bit_length()-1]
            counts["normalized_A_B"]+=1
            for c_mask in C5mask:
                if unions[full^c_mask].bit_count()<=5:
                    counts["balanced"]+=1
            for S,Dmask in enumerate(unions):
                v=Q-S.bit_count()+Dmask.bit_count()
                counts["min_total"]=min(counts["min_total"],v)
                if v<=10:
                    counts["sum_le10"]+=1
                    if counts["explicit"] is None:
                        C=[i for i in range(Q) if not(S>>i)&1]
                        D=[i for i in range(Q) if (Dmask>>i)&1]
                        if not all((x+y)%Q in C or (x+m*y)%Q in D for x in A for y in B):
                            raise RuntimeError("invalid cover")
                        counts["explicit"]=[A,B,C,D]
    result[str(m)]=counts
print(json.dumps(result,indent=2))
