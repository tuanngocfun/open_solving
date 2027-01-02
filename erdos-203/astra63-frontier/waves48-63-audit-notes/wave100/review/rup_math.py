"""Independent propositional proof verification, no solver internals or checker dependency in oracle."""
import argparse
import itertools
import json
import pathlib
import random
import sys
import subprocess
import tempfile
from collections import Counter
parser=argparse.ArgumentParser()
parser.add_argument("source",type=pathlib.Path)
parser.add_argument("--cpp-checker",type=pathlib.Path,required=True)
args=parser.parse_args()
sys.path.insert(0,str(args.source))
from w100_cdcl_rup_solver import solve_cnf_with_rup
from w100_rup_lrat_checker import verify_rup_proof

def assignments(n):
    return itertools.product([False,True], repeat=n)

def satisfies(c,a):
    return any(a[abs(l)-1] == (l>0) for l in c)

def semantic_sat(n,c):
    return any(all(satisfies(cl,a) for cl in c) for a in assignments(n))

def independent_rup(n,clauses,proof):
    db={i+1:set(c) for i,c in enumerate(clauses)}
    last=len(db)
    steps=0
    empty=False
    for line in proof.splitlines():
        if not line.strip():
            continue
        if empty:
            raise ValueError("trailing proof")
        tokens=list(map(int,line.split()))
        i,*rest=tokens
        z=rest.index(0)
        c=set(rest[:z])
        hints=rest[z+1:-1]
        if i<=last or rest[-1]!=0 or not hints or any(abs(l)>n or -l in c for l in c):
            raise ValueError("invalid proof format")
        vals={-l for l in c}
        for j,h in enumerate(hints):
            hc=db[h]
            if hc & vals:
                raise ValueError("satisfied reason")
            unknown={l for l in hc if -l not in vals}
            if len(unknown)>1:
                raise ValueError("not unit")
            if not unknown:
                if j!=len(hints)-1:
                    raise ValueError("early conflict")
                break
            vals |= unknown
        else:
            raise ValueError("no conflict")
        db[i]=c
        steps+=1
        last=i
        empty=not c
    if not empty:
        raise ValueError("no proved empty clause")
    return steps

def trial(n,clauses):
    sat=semantic_sat(n,clauses)
    r=solve_cnf_with_rup(n,clauses)
    if r["result"]!=("SAT" if sat else "UNSAT"):
        raise ValueError(("result",n,clauses,r))
    if sat:
        a=[r["model"][i] for i in range(1,n+1)]
        if not all(satisfies(c,a) for c in clauses):
            raise ValueError("model")
        return "SAT",0
    p=r["proof_text"]
    steps=independent_rup(n,clauses,p)
    d=f"p cnf {n} {len(clauses)}\n"+"".join(" ".join(map(str,c))+" 0\n" for c in clauses)
    check=verify_rup_proof(d,p)
    if check["status"]!="PASS":
        raise ValueError("stock verdict")
    with tempfile.TemporaryDirectory() as t:
        a,b=pathlib.Path(t)/"cnf",pathlib.Path(t)/"proof"
        a.write_text(d); b.write_text(p)
        c=subprocess.run([str(args.cpp_checker),str(a),str(b)],capture_output=True,text=True)
        if c.returncode or json.loads(c.stdout)!=check:
            raise ValueError("dual verdict mismatch")
    counts["dual_rup"]+=1
    return "UNSAT",steps

rng=random.Random(100127)
counts=Counter()
def record(n,c,group):
    result,steps=trial(n,c)
    counts[group]+=1
    counts[result]+=1
    counts["proof_steps"]+=steps

# All subsets of canonical non-tautological clauses on 0,1,2 variables.
for n in range(3):
    cs=[[sgn*(v+1) for v,sgn in enumerate(row) if sgn] for row in itertools.product([-1,0,1],repeat=n)]
    for m in range(1<<len(cs)):
        record(n,[c for i,c in enumerate(cs) if m>>i&1],"exhaustive")
# Distinct random small formulas, including repeated literals and tautology clauses.
for _ in range(5000):
    n=rng.randrange(1,8)
    cs=[]
    for j in range(rng.randrange(0,31)):
        k=rng.randrange(1,6)
        c=[rng.choice([-1,1])*rng.randrange(1,n+1) for _ in range(k)]
        cs.append(c)
    record(n,cs,"seeded")
# Dense formulas with no unit or repeated literals; exercises learning.
for _ in range(1500):
    n=rng.randrange(3,9)
    cs=[]
    for j in range(rng.randrange(n,8*n)):
        k=rng.choice([2,3,3,3])
        cs.append([rng.choice([-1,1])*v for v in rng.sample(range(1,n+1),k)])
    record(n,cs,"dense_no_units")
# Explicit all empty clause and contradictory root unit placements.
for base in ([[],[1],[-1],[2,-2]],[[1],[-1],[2],[-2]]):
    for cs in itertools.permutations(base):
        record(2,cs,"initial_order")
print(json.dumps(dict(counts),sort_keys=True,indent=2))
