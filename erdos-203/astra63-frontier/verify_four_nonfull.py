"""Use exact off-base saving, then screen every three-exception pool."""
import csv
from fractions import Fraction as F
from itertools import combinations
from verify_offbase_pilot import offbase
from verify_three_exception_reduction import (
    HERE, DATA, CAP, BASE, SINGLE, OLD_GAP, HEAVY_THRESHOLD,
    factors, inflate, fold_caps, schedule, from_method, verify_gcd_residuals, require,
)

def main():
    gain=offbase()
    d={}
    with (HERE/"three_nonfull_pairs.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            pair=(int(r["p1"]),int(r["p2"]))
            caps=from_method(r["method"])
            # Compare every product with CAP even for hypothetical arbitrary e.
            p=F(1)
            for c in caps.values():
                p*=c
            require(p<=CAP,"reference modification exceeds cutoff cap")
            d[pair]=(F(r["original_upper"])-gain,caps)
    eta=min(1-u for u,_ in d.values())
    require(len(d)==309 and 0<eta<=gain
            and eta==F(80262102074309019,2000000000000000000),"uniform two-exception reserve")
    threshold=eta/CAP
    lo,hi=0,21332
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**3*threshold**4<=1:
            lo=mid
        else:
            hi=mid
    sched=schedule()
    require(all(F(100,100-pct)**4<=q for q,pct in sched.items())
            and F(10,7)**4<=5,"w bound")
    w=lambda e: inflate(e,F(1,e),{q:F(100,100-sched.get(q,30)) for q in factors(e) if q>=5})
    # Predecessor GCD routine scans orders through 21,331. No e above lo
    # can reach this threshold, so that larger scan is harmless.
    rows=sorted((p,e,w(e)) for p,e in (map(int,l.split()) for l in
                (DATA/"order35000_pool.txt").read_text().splitlines())
                if e<=lo and e!=p-1 and w(e)>=threshold)
    n,maxe=verify_gcd_residuals(rows,w,threshold)
    require([p for p,_,_ in rows]==[23,47,71,73,431],"five-prime census")
    print("Cutoff:",lo,"eligible orders and last order:",(n,maxe),"rows:",rows)
    out=[]
    for tri in combinations(rows,3):
        test=[]
        for a,b in combinations(tri,2):
            z=next(r for r in tri if r not in (a,b))
            if (a[0],b[0]) in d:
                upper,caps=d[a[0],b[0]]
                test.append(upper+inflate(z[1],z[2],caps))
        require(bool(test),"no audited pair for triple")
        out.append((min(test),tuple(r[0] for r in tri)))
    require(len(out)==10,"incomplete triple census")
    worst=max(out)
    require(worst==(F(4084538683538884227961,4100250000000000000000),(23,47,71)) and worst[0]<1,
            "some triple is not excluded")
    print("Exact bounds:",sorted(out,key=lambda r:r[1]))
    print("Worst:",worst)

if __name__=="__main__":
    main()
