from itertools import combinations, product
from collections import Counter
from math import gcd
import json
S=list(product(range(4), repeat=2))
P=[5,7,13]
E=[11,31,41,61]
def masks(p):
    return [sum(1<<i for i,(a,b) in enumerate(S) if (pow(2,a,p)*pow(3,b,p)*r+1)%p==0) for r in range(p)]
weights={p:max(map(int.bit_count,masks(p))) for p in P+E}
full=0
cases=[]
for k in range(3):
    for Q in combinations(E,k):
        moduli=P+list(Q)
        bound=sum(weights[p] for p in moduli)
        # brute CRT assignment via distinct masks to cover all possible m
        pools=[list(set(masks(p))) for p in moduli]
        all_n=0
        max_cov=0
        for m in product(*pools):
            union=0
            for x in m: union |= x
            all_n+=1
            max_cov=max(max_cov,union.bit_count())
        full+=all_n
        if max_cov>=len(S) or bound>=len(S): raise RuntimeError(Q)
        cases.append(dict(Q=Q,bound=bound,actual_max_union=max_cov,residue_mask_tuples=all_n))
print(json.dumps(dict(weights=weights,cases=cases,total_distinct_mask_assignment_tuples=full,G12=gcd(2**12-1,3**12-1),G60=gcd(2**60-1,3**60-1)),indent=2))
