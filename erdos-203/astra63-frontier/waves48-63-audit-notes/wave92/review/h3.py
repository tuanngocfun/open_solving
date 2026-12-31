"""Independent finite geometry checks; no source imports. Run python3 -B h3.py."""
from collections import Counter, defaultdict

def require(cond):
    if not cond:
        raise RuntimeError("incidence mismatch")

def inspect(p, lines, n, missing):
    # ax + by = c with first nonzero coefficient normalized to 1.
    count = Counter()
    hits = defaultdict(list)
    for a,b,c in sorted(lines):
        require((a==1 or (a==0 and b==1)) and 0<=b<p and 0<=c<p)
        count[a,b]+=1
        for t in range(p):
            pt = ((c-b*t)%p,t) if a else (t,c)
            hits[pt].append((a,b,c))
    require(len(lines)==n and len(hits)==p*p and p+1-len(count)==missing)
    hist=Counter(map(len,hits.values()))
    private=Counter(v[0] for v in hits.values() if len(v)==1)
    full=max(count.values())==p or max(hist)==p+1
    print(p,n,missing,dict(sorted(hist.items())),full)
    return full, hist, private

for p in (5,7,43):
    V={(1,0,t) for t in range(p)}
    P={(1,t,0) for t in range(p)}|{(0,1,0)}
    require(inspect(p,V,p,p)[0] and inspect(p,P,p+1,0)[0])
    require(inspect(p,V|{(1,t,0) for t in range(1,p)},2*p-1,1)[0])
    Q={t*t%p for t in range(1,p)}
    C={(1,0,t) for t in Q|{0}}|{(0,1,t) for t in Q|{0}}|{(1,-t%p,0) for t in Q}
    n=(3*p+1)//2
    full,hist,private=inspect(p,C,n,(p-1)//2)
    require(not full and len(private)==n and set(private.values())=={(p-1)//2})
    if p==43:
        require(hist=={1:1365,2:42,3:441,23:1})
        # Add 20 of 21 missing directions, preserving no full pencil.
        D=C|{(1,b,1) for b in sorted(set(range(p))-{b for a,b,c in C if a})[:20]}
        require(not inspect(p,D,85,1)[0])
print("PASS: affine incidence checks only")
