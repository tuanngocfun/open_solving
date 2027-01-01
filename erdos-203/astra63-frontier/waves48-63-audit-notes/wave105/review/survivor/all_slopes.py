from itertools import combinations
from collections import Counter
import json
q=11
def match(adj):
    mate={}
    def add(u,seen):
        for v in adj[u]:
            if v in seen: continue
            seen.add(v)
            if v not in mate or add(mate[v],seen): mate[v]=u; return True
        return False
    for u in range(q): add(u,set())
    return len(mate)
hist={}; examples={}; balanced_counts={}; mincovers={}
for m in range(2,q):
    counts=Counter(); n_balanced=0; n_min=0
    for A in combinations(range(q),3):
        for holes in combinations(range(q),2):
            B=tuple(y for y in range(q) if y not in holes)
            adj=[set() for _ in range(q)]
            for x in A:
                for y in B: adj[(x+y)%q].add((x+m*y)%q)
            size=match(adj); counts[size]+=1
            if size>=q: continue
            # Enumerate all C to count c+d<=10 and balanced dimensions.
            masks=[sum(1<<v for v in row) for row in adj]
            dp=[0]*(1<<q)
            for z in range(1,1<<q):
                i=z&-z; dp[z]=dp[z^i]|masks[i.bit_length()-1]
                c=q-z.bit_count(); d=dp[z].bit_count()
                if c+d<=10:
                    n_min+=1
                    C=[i for i in range(q) if not (z>>i)&1]; D=[i for i in range(q) if (dp[z]>>i)&1]
                    examples.setdefault(str(m),{"A":A,"B":B,"C":C,"D":D,"verified_pairs":sum((x+y)%q in C or (x+m*y)%q in D for x in A for y in B)})
                    if c==5 and d<=5: n_balanced+=1
    hist[str(m)]=dict(counts); balanced_counts[str(m)]=n_balanced; mincovers[str(m)]=n_min
print(json.dumps({"matching_histograms":hist,"c_plus_d_le_10_counts":mincovers,"balanced_5_5_counts":balanced_counts,"examples":examples},indent=2))
