#!/usr/bin/env python3
"""Independent finite-domain auditor: exact trial factoring, arithmetic residue coverage, union DP.
Read only fixture constants via AST, not any implementation in the source."""
import ast
import json
import math
import sys
from pathlib import Path

def fixtures(path):
    tree=ast.parse(path.read_text(encoding="utf-8"))
    wanted={"VERIFIED_MINIMAL_UNSAT_CORES","VERIFIED_DELETION_WITNESSES","CODEX_W98_SAT_REGRESSION_FIXTURES"}
    d={}
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target,ast.Name) and node.target.id in wanted:
            d[node.target.id]=ast.literal_eval(node.value)
    if set(d)!=wanted: raise ValueError("fixture sets absent")
    return [d[k] for k in ("VERIFIED_MINIMAL_UNSAT_CORES","VERIFIED_DELETION_WITNESSES","CODEX_W98_SAT_REGRESSION_FIXTURES")]

def factor(n):
    f={}
    x=2
    while x*x<=n:
        while n%x==0:
            f[x]=f.get(x,0)+1
            n//=x
        x=3 if x==2 else x+2
    if n>1: f[n]=f.get(n,0)+1
    return f

def full_coverage(S, ps):
    # All admissible residue bins, and no-bin choice (model allows at most one bin per prime).
    states={0}
    counts=[]
    for p in ps:
        masks={0}
        for r in range(p):
            masks.add(sum(1<<i for i,(a,c) in enumerate(S) if (r*(2**a)*(3**c)+1)%p==0))
        states={a|b for a in states for b in masks}
        counts.append({"p":p,"distinct_masks":len(masks),"states":len(states)})
    full=(1<<len(S))-1
    return full in states, counts, max(map(int.bit_count,states))

def covered(S, ps, m):
    return [q for q in S if any((m*2**q[0]*3**q[1]+1)%p==0 for p in ps)]

def verify(path):
    cores, witnesses, old=fixtures(path)
    cases=[]
    for L,S in sorted(cores.items()):
        G=math.gcd(2**L-1,3**L-1)
        fac=factor(G)
        if math.prod(p**e for p,e in fac.items())!=G: raise RuntimeError("incomplete factorization")
        ps=list(fac)
        full, masks, maximum=full_coverage(S,ps)
        if full or len(S)!=len(set(S)) or set(witnesses[L])!=set(S):
            raise RuntimeError(f"not an UNSAT set or mismatched witness keys L={L}")
        dels=[]
        for x,m in sorted(witnesses[L].items()):
            sub=[p for p in S if p!=x]
            sat, data, max_cov=full_coverage(sub,ps)
            witness_ok=covered(S,ps,m)==sub
            if not sat or not witness_ok or not 0<=m<G:
                raise RuntimeError(f"deletion proof invalid L={L} x={x}")
            dels.append({"deleted":x,"m":m,"crt_covered_count":len(sub),"dp_sat":sat,"in_range":True})
        cases.append({"L":L,"G":G,"factorization":fac,"core":S,"n":len(S),"full_dp_sat":full,
                      "maximum_union":maximum,"states":masks,"deletions":dels})
    regress=[]
    for L,(S,m) in sorted(old.items()):
        G=math.gcd(2**L-1,3**L-1)
        ps=list(factor(G))
        sat,_,_=full_coverage(S,ps)
        if not sat or covered(S,ps,m)!=S: raise RuntimeError(f"old SAT regression invalid L={L}")
        regress.append({"L":L,"m":m,"SAT":sat,"points":len(S)})
    return {"status":"PASS","cases":cases,"deletions":sum(len(c["deletions"]) for c in cases),"old_SAT_regression":regress}

if __name__=="__main__":
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path("w99_compact_amo_binder.py")
    print(json.dumps(verify(p),indent=2,sort_keys=True))
