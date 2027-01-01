"""Replay four strict-budget witness sets via independent scalar counting."""
import json, math, sys
from collections import Counter
from pathlib import Path
rows=json.loads(Path(sys.argv[1]).read_text())["rows"]
out=[]
def isprime(p):
    return p >= 2 and all(p%d for d in range(2, math.isqrt(p)+1))
for r in rows:
    if r["strict_budget_holds"]:
        continue
    L, threshold, gap = r["L"],int(r["threshold"]),r["gap"]
    qs=r["claimed_K_actual_q"]
    if len(qs)!=len(set(qs)) or len(qs)!=r["claimed_K"]: raise ValueError("distinct count")
    weights=[]
    for q in qs:
        if q<=threshold or not isprime(q): raise ValueError("prime/range")
        if pow(2,L,q)==1 and pow(3,L,q)==1: raise ValueError("not external to P_L")
        # direct scalar residue tally on stated 40x50 grid
        counts=Counter(pow(2,a,q)*pow(3,b,q)%q for a in range(40) for b in range(50))
        weights.append(max(counts.values()))
    total=sum(weights)
    if total != r["claimed_K_actual_sum"] or total < gap: raise ValueError("witness disagrees")
    out.append(dict(L=L,threshold=threshold,K=len(qs),actual_sum=total,gap=gap,weights=weights,q_ext=qs))
if len(out)!=4: raise ValueError("expected four budget failures")
print(json.dumps(dict(status="PASS",cases=out),indent=2))
