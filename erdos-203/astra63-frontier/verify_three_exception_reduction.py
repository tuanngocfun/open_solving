"""Finite screen for exactly-three-exception covers. Not a >=4 proof."""
import csv
import itertools
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import gcd, isqrt
import re

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "combined-screen/data"
ETA = F(314961538045183879801,333558000000000000000000)
LIMIT = 21331
CAP = F(5,3)
BASE = F(9705983506762959,10**16)
SAVING = F(89,5184)
HEAVY_THRESHOLD = F(69,50000)*F(6,7)
OLD_GAP = F(69,50000)
# Each pair is (upper for full-order family, reference factor coordinate).
SINGLE = {23:(F(9971685603074600,10**16),11),
          47:(F(9794970318103465,10**16),23),
          71:(F(9933157370969393,10**16),7)}

def require(ok,label):
    if not ok:
        raise ValueError(label)

def factors(n):
    for q in range(2,isqrt(n)+1):
        if n%q==0:
            yield q
            while n%q==0:
                n//=q
    if n>1:
        yield n

def schedule():
    return {int(q):int(n) for q,n in
            (s.split() for s in (DATA/"primitive_weighted_schedule.tsv").read_text().splitlines())}

def fold_caps(indices):
    return {q:F(q,q-n) for q,n in Counter(indices).items() if q}

def from_method(s):
    if s.startswith("uniform projections:"):
        return fold_caps(map(int,re.match(r"uniform projections: (\d+),(\d+)",s).groups()))
    if s.startswith("conditional 5-to-7"):
        extra=re.findall(r"project (\d+) for",s)
        return fold_caps((7,*map(int,extra)))
    if s.startswith("project 43 for"):
        return fold_caps(map(int,re.findall(r"project (\d+) for",s)))
    raise ValueError(s)

def inflate(e,w,caps):
    for q,c in caps.items():
        if q==0 or e%q==0:
            w*=c
    return w

def verify_gcd_residuals(rows, weight, threshold):
    @lru_cache(None)
    def G(e):
        return gcd(2**e-1,3**e-1)
    by_order=defaultdict(list)
    for p,e,_ in rows:
        require(p>3 and p-1>e and (p-1)%e==0
                and all(p%d for d in range(2,isqrt(p)+1))
                and pow(2,e,p)==pow(3,e,p)==1
                and all(pow(2,e//r,p)!=1 or pow(3,e//r,p)!=1 for r in factors(e)),
                "bad candidate row")
        by_order[e].append(p)
    eligible=[]
    for e in range(1,LIMIT+1):
        if weight(e)<threshold:
            continue
        eligible.append(e)
        n=G(e)
        for d in (e+1,*(G(e//r) for r in factors(e))):
            while (g:=gcd(n,d))>1:
                n//=g
        for p in by_order[e]:
            require(n%p==0,"listed prime absent from primitive residual")
            while n%p==0:
                n//=p
        require(n==1,f"incomplete candidate pool at order {e}")
    return len(eligible),max(eligible)

def main():
    st=schedule()
    require(all(F(100,100-st.get(q,30))**4<=q for q in st)
            and F(10,7)**4<=5,"w bound")
    t=ETA/CAP
    require(LIMIT**3*t**4<=1<(LIMIT+1)**3*t**4,"order cutoff")
    require(min(OLD_GAP,SAVING) > ETA,"reserve for pairs outside ledger")
    w=lambda e: inflate(e,F(1,e),{q:F(100,100-st.get(q,30)) for q in factors(e) if q>=5})
    # Use the published order-35000 table as input, then check the
    # relevant primitive GCD residuals independently, without factoring.
    rows=sorted((p,e,w(e)) for p,e in
                (map(int,line.split()) for line in (DATA/"order35000_pool.txt").read_text().splitlines())
                if e<=LIMIT and e!=p-1 and w(e)>=t)
    require(len(rows)==298 and len({p for p,_,_ in rows})==298
            and max(e for _,e,_ in rows)==3850,"candidate census")
    census=verify_gcd_residuals(rows,w,t)
    print("Eligible orders (count, max), GCD residuals:",census,flush=True)
    with (HERE/"three_nonfull_pairs.csv").open(newline="") as f:
        cert={(int(z["p1"]),int(z["p2"])):(F(z["exact_upper"]),from_method(z["method"]))
              for z in csv.DictReader(f)}
    require(len(cert)==309 and min(1-u for u,_ in cert.values())==ETA,"pair ledger reserve")
    # Extend ledger with simpler predecessor bounds on every pair (does not
    # require these redundant bounds to attain the global reserve).
    def options(i,j):
        p,e,x=rows[i]
        r,f,y=rows[j]
        if (p,r) in cert:
            yield cert[p,r]
        yield BASE+x+y-SAVING,{}
        for a,order,v in ((p,f,y),(r,e,x)):
            if a in SINGLE:
                b,q=SINGLE[a]
                caps=fold_caps((q,))
                yield b+inflate(order,v,caps)-SAVING,caps
        # With a light row, the old uniform single-exception gap witnesses
        # this bound. Its actual extra factor can be unknown; 7/6 is safe.
        for v in (x,y):
            if v<HEAVY_THRESHOLD:
                yield 1-OLD_GAP+F(7,6)*v-SAVING,{0:F(7,6)}
    n=len(rows)
    adj={}
    for i,j in itertools.combinations(range(n),2):
        opts=list(options(i,j))
        require(min(u for u,_ in opts)<=1-ETA,"no explicit pair witness for the global gap")
        good=0
        for k,(_,e,v) in enumerate(rows):
            if i==k or j==k:
                continue
            if all(u+inflate(e,v,m)>=1 for u,m in opts):
                good|=1<<k
        adj[i,j]=good
    survivors=[]
    for i,j in itertools.combinations(range(n),2):
        ks=adj[i,j]>>(j+1)
        while ks:
            bit=ks&-ks
            k=j+bit.bit_length()
            ks-=bit
            if (adj[i,k]>>j)&1 and (adj[j,k]>>i)&1:
                survivors.append(tuple(rows[index][0] for index in (i,j,k)))
    print("Order cutoff:",LIMIT,"eligible prime rows:",len(rows))
    print("Three-exception tuples surviving:",len(survivors))
    print("First 20:",survivors[:20])
    print("Frequent primes:",Counter(p for t in survivors for p in t).most_common(15))
    return survivors

if __name__=="__main__":
    main()
