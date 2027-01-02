from itertools import product
import json
checks=0
for n in range(7):
    for w in product(range(4), repeat=n):
        sortedw=sorted(w, reverse=True)
        for s in range(1<<n):
            selected=[w[i] for i in range(n) if s>>i&1]
            for k in range(len(selected),n+2):
                checks+=1
                if sum(selected)>sum(sortedw[:k]): raise RuntimeError((w,selected,k))
print(json.dumps({"sublist_topk_checks":checks,"max_length":6,"weights":[0,1,2,3],"status":"PASS"},indent=2))
