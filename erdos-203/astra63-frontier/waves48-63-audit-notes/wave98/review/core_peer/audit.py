"""Independent finite coverage oracle for five supplied fixtures."""
import ast, sys, math, json, itertools
from pathlib import Path
src=Path(sys.argv[1])/'w98_compact_amo_binder.py'
tree=ast.parse(src.read_text())
cores=next(ast.literal_eval(x.value) for x in tree.body if isinstance(x,ast.AnnAssign) and isinstance(x.target,ast.Name) and x.target.id=='VERIFIED_MINIMAL_UNSAT_CORES')
def factors(n):
    out=[]; d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1: out.append(n)
    return out
def oracle(ps, pts):
    states={0: []}
    ns=[]
    for p in ps:
        # Direct modular integer evaluation, not binder residue routines.
        domains={}
        for r in range(p):
            mask=sum(1<<i for i,(a,b) in enumerate(pts) if (r*pow(2,a,p)*pow(3,b,p)+1)%p==0)
            domains.setdefault(mask,r)
        ns.append(len(domains))
        states={a|b: w+[(p,r)] for a,w in states.items() for b,r in domains.items()}
    full=(1<<len(pts))-1
    witness=states.get(full)
    if witness is not None:
        P=math.prod(ps)
        m=sum(r*(P//p)*pow(P//p,-1,p) for p,r in witness)%P
        cover=[[p for p in ps if (m*pow(2,a,p)*pow(3,b,p)+1)%p==0] for a,b in pts]
        if not all(cover): raise RuntimeError("oracle inconsistent")
        return {"status":"SAT","m":m,"modulus":P,"residues":dict(witness),"cover":cover,"domain_sizes":ns,"reachable_masks":len(states)}
    return {"status":"UNSAT","max_union":max(x.bit_count() for x in states),"domain_sizes":ns,"reachable_masks":len(states)}
out={}
for L,pts in cores.items():
    g=math.gcd((1<<L)-1,3**L-1); ps=factors(g)
    full=oracle(ps,pts); deletions=[oracle(ps,pts[:i]+pts[i+1:]) for i in range(len(pts))]
    out[L]={"gcd":g,"primes":ps,"points":pts,"full":full,"deletions":deletions,"inclusion_minimal_unsat":full["status"]=="UNSAT" and all(x["status"]=="SAT" for x in deletions)}
    if full["status"] == "UNSAT" and not out[L]["inclusion_minimal_unsat"]:
        for k in range(1,len(pts)+1):
            mins=[list(s) for s in itertools.combinations(pts,k) if oracle(ps,s)["status"]=="UNSAT"]
            if mins:
                out[L]["minimum_subset_size"]=k
                out[L]["minimum_unsat_subsets"]=mins
                break
print(json.dumps(out,sort_keys=True,indent=2))
