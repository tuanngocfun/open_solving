#!/usr/bin/env python3
"""Exact existential-projection test and AMO sizing. Run from review dir."""
from itertools import combinations, product
import json, math, random
from pathlib import Path

def require(x):
    if not x:
        raise RuntimeError("oracle invariant failed")

def pair(vs):
    return [(-a,-b) for a,b in combinations(vs,2)]

def commander(n,b):
    """Deterministic, no auxiliary for singleton group; root pairwise."""
    require(b>=2)
    vs=list(range(1,n+1)); next_id=n+1; clauses=[]
    while len(vs)>b:
        above=[]
        for i in range(0,len(vs),b):
            ch=vs[i:i+b]
            if len(ch)==1:
                above.extend(ch); continue
            c=next_id; next_id+=1
            clauses.extend(pair(ch))
            clauses.extend((-v,c) for v in ch)
            above.append(c)
        vs=above
    clauses.extend(pair(vs))
    return next_id-n-1, clauses

def binary(n):
    k=max(n-1,0).bit_length()
    return k,[(-x,(n+j+1) if (x-1)>>j&1 else -(n+j+1)) for x in range(1,n+1) for j in range(k)]

def count_commander(n,b):
    # Group-size recurrence, independent of literal table generator.
    c=a=0
    while n>b:
        q,r=divmod(n,b)
        a+=q+(r>=2); c+=q*(b*(b-1)//2+b)
        if r>=2: c+=r*(r-1)//2+r
        n=q+bool(r)
    return a,c+n*(n-1)//2

def check_projection(fn, upto=8):
    n_inputs=n_extensions=0
    for n in range(upto+1):
        aux, clauses=fn(n)
        require(all(0<abs(v)<=n+aux for c in clauses for v in c))
        for x in product((False,True),repeat=n):
            sat=False
            for y in product((False,True),repeat=aux):
                z=x+y
                n_extensions+=1
                sat |= all(any(z[abs(v)-1] == (v>0) for v in c) for c in clauses)
            n_inputs+=1
            require(sat == (sum(x)<=1))
    return {"primary_assignments":n_inputs,"combined_assignments":n_extensions}

def factor_pool(l):
    G=math.gcd(2**l-1,3**l-1); r=G; d=2; fact=[]
    while d*d <= r:
        if r%d==0:
            e=0
            while r%d==0:
                r//=d;e+=1
            fact.append((d,e))
        d=3 if d==2 else d+2
    if r>1:fact.append((r,1))
    require(math.prod(p**e for p,e in fact)==G)
    require(all(all(p%d for d in range(2,math.isqrt(p)+1)) for p,e in fact))
    return [p for p,e in fact]

def seeds(l,n,initial=()):
    p=set(initial)|{(0,0)}; r=random.Random(2026097)
    while len(p)<n:p.add((r.randrange(l),r.randrange(l)))
    return p

def estimates(l,points,primes):
    # Count product bins, inverse-negative residue map is bijective.
    bins=[len({pow(2,a,p)*pow(3,b,p)%p for a,b in points}) for p in primes]
    orig=sum(bins)
    makers={"pairwise": lambda n:(0,n*(n-1)//2),
            "sequential": lambda n:(max(0,n-1), max(0,3*n-4)) if n>=2 else (0,0),
            "binary":lambda n:(max(0,n-1).bit_length(),n*max(0,n-1).bit_length())}
    for b in (2,3,4,5,6,8):
        makers["commander"+str(b)]=lambda n,b=b:count_commander(n,b)
    ans={}
    for name,m in makers.items():
        a,c=zip(*(m(n) for n in bins))
        v=orig+sum(a); cl=len(points)+sum(c)
        ans[name]={"vars":v,"clauses":cl,"input_caps":v<=20000 and cl<=200000,"remaining_clause_cap":200000-cl}
    return {"n":len(points),"primary":orig,"schemes":ans}

def main():
    checks={}
    for b in (2,3,4,5,6,8):
        f=lambda n,b=b:commander(n,b)
        checks[str(b)]=check_projection(f)
        for n in range(513):
            ac,cl=f(n)
            require((ac,len(cl))==count_commander(n,b))
    checks["binary"]=check_projection(binary)
    rows={}; here=Path(__file__).resolve().parent
    for l in (55440,65520):
        primes=factor_pool(l)
        deterministic=[estimates(l,seeds(l,n),primes) for n in (400,500)]
        data=[json.loads(z) for z in (here/("cegar_%d.jsonl"%l)).read_text().splitlines()]
        pt={tuple(t) for t in data[0]["initial_points"]}
        for row in data:
            if "added" in row:pt.add(tuple(row["added"]))
        require(len(pt)==data[-1]["final_point_count"])
        actual=estimates(l,pt,primes)
        extended=[estimates(l,seeds(l,n,pt),primes) for n in (400,500)]
        rows[str(l)]={"complete_pool_size":len(primes),"deterministic_seeds":deterministic,
                      "actual_trace_final":actual,"trace_plus_seeded_extension":extended}
    print(json.dumps({"projection":checks,"count_recurrence_n0_512":6*513,"rows":rows,"status":"SCOPED_PASS"},indent=2,sort_keys=True))

if __name__=="__main__":main()
