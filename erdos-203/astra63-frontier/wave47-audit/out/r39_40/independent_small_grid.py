from itertools import combinations
from math import comb
import json
from pathlib import Path

def direct(q, a, b, c, d, m):
    # Arbitrary x/y translations center both residual sets, because a,b != 0 mod q.
    A=[S for S in combinations(range(q),a) if sum(S)%q==0]
    B=[S for S in combinations(range(q),b) if sum(S)%q==0]
    C=[S for S in combinations(range(q),c)]
    n=0
    for aa in A:
        for bb in B:
            pts=[((x+y)%q,(x+m*y)%q) for x in aa for y in bb]
            for cc in C:
                n+=1
                cc=set(cc)
                dd={v for u,v in pts if u not in cc}
                if len(dd)<=d:
                    return dict(q=q,m=m,sizes=[a,b,c,d],cases=n,witness=[aa,bb,sorted(cc),sorted(dd)])
    return dict(q=q,m=m,sizes=[a,b,c,d],cases=n,witness=None)
rows=[direct(11,4,4,3,3,m) for m in (5,9)]
rows.extend(direct(11,4,6,5,3,8) for _ in range(1))
print(json.dumps(rows,indent=2))
if any(row["witness"] is not None for row in rows):
    raise RuntimeError("Found cover")
Path("small_grid_results.json").write_text(json.dumps(rows,indent=2)+"\n")
