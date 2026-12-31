"""Independent AMO projection oracle and exact size census (finite mathematical encoding only)."""
import json,math,itertools,sys,os
from pathlib import Path
src=Path(os.environ.get("W99_SOURCE",str(Path(__file__).resolve().parent.parent/"incoming")))
sys.path.insert(0,str(src))
import w99_compact_amo_binder as binder
import w99_m1_arithmetic_freeze as arith
def up(clauses, assignment):
    assignments=dict(assignment)
    while True:
        changed=False
        for c in clauses:
            if any(assignments.get(abs(v)) == (v>0) for v in c): continue
            u=[v for v in c if abs(v) not in assignments]
            if not u:return None
            if len(u)==1:
                v=u[0];assignments[abs(v)]=v>0; changed=True
        if not changed:return assignments
def sat(clauses,assignment):
    a=up(clauses,assignment)
    if a is None:return False
    for c in clauses:
        if any(a.get(abs(v))==(v>0) for v in c):continue
        v=next(abs(v) for v in c if abs(v) not in a)
        return sat(clauses,dict(a,**{} )|{v:False}) or sat(clauses,a|{v:True})
    return True
out={}
for enc in binder.SUPPORTED_ENCODINGS:
    stats={"projection_checks":0,"single_positive_up_checks":0,"two_positive_up_checks":0,"large_k":{}}
    for k in range(13):
        C,nxt=binder.encode_amo_group(list(range(1,k+1)),enc,k+1)
        if any(not c or any(not 1<=abs(v)<nxt for v in c) for c in C):raise RuntimeError("invalid variable")
        for bits in range(1<<k):
            got=sat(C,{i+1:bool(bits>>i&1) for i in range(k)})
            if got!=(bits.bit_count()<=1):raise RuntimeError((enc,k,bits,got))
            stats["projection_checks"]+=1
        for i in range(1,k+1):
            a=up(C,{i:True})
            if a is None or any(a.get(j)!=False for j in range(1,k+1) if j!=i):raise RuntimeError((enc,k,i))
            stats["single_positive_up_checks"]+=1
        for i,j in itertools.combinations(range(1,k+1),2):
            if up(C,{i:True,j:True}) is not None:raise RuntimeError((enc,k,i,j))
            stats["two_positive_up_checks"]+=1
    for k in (17,33,65):
        C,nxt=binder.encode_amo_group(list(range(1,k+1)),enc,k+1)
        if not sat(C,{i:False for i in range(1,k+1)}):raise RuntimeError("hidden ALO")
        for i in range(1,k+1):
            a=up(C,{i:True})
            if a is None or any(a.get(j)!=False for j in range(1,k+1) if j!=i):raise RuntimeError((enc,k,i))
        for i,j in itertools.combinations(range(1,k+1),2):
            if up(C,{i:True,j:True}) is not None:raise RuntimeError((enc,k,i,j))
        stats["large_k"][str(k)]={"all_zero":True,"single":k,"pair":math.comb(k,2),"aux":nxt-k-1,"clauses":len(C)}
    out[enc]=stats
sizes={}
for L in (55440,65520):
    primes=[r["p"] for r in arith.build_frozen_arithmetic(L)["prime_records"]]
    rows={}
    for n in (400,500,600,800):
        pts=[(i//25,i%25) for i in range(n)]
        counts={}
        # Independent direct count of distinct point-cover residues and AMO formula.
        ks=[len({-pow((pow(2,a,p)*pow(3,c,p))%p,-1,p)%p for a,c in pts}) for p in primes]
        def count(k,enc):
            if k<=1:return 0,0
            if enc=="pairwise" or (enc in ("commander4","commander8","block8") and k<=4):return 0,math.comb(k,2)
            if enc=="sinz":return k-1,3*k-4
            if enc=="binary":
                b=(k-1).bit_length();return b,k*b
            g=4 if enc=="commander4" else 8
            blocks=[min(g,k-i) for i in range(0,k,g)]
            v=sum(t>1 for t in blocks)
            c=sum(math.comb(t,2)+(t if t>1 else 0) for t in blocks)
            if enc=="block8":return v,c+math.comb(len(blocks),2)
            vv,cc=count(len(blocks),enc);return v+vv,c+cc
        for enc in binder.SUPPORTED_ENCODINGS:
            r=binder.compile_covering_cnf(pts,primes,enc)
            primary=sum(ks);nv=primary;nc=n
            for k in ks:
                v,c=count(k,enc);nv+=v;nc+=c
            if (nv,nc)!=(r["num_vars"],r["num_clauses"]):raise RuntimeError((L,n,enc,nv,nc))
            if primary!=r["num_primary_vars"]:raise RuntimeError("primary mismatch")
            counts[enc]={"variables":nv,"clauses":nc,"in_caps": nv<=20000 and nc<=200000}
        rows[str(n)]=counts
    sizes[str(L)]=rows
print(json.dumps({"status":"PASS","projection":out,"sizing_width25":sizes},indent=2,sort_keys=True))
