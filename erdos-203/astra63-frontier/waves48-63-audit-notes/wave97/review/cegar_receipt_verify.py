#!/usr/bin/env python3
"""Independently replay retained ordinary mathematical CEGAR receipts, no W97 imports."""
import json,sys,math,random,hashlib,itertools
from pathlib import Path
def req(ok,msg):
    if not ok: raise RuntimeError(msg)
def isprime(p):
    return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
def replay(path):
    xs=[json.loads(x) for x in Path(path).read_text().splitlines() if x.strip()]
    start=xs[0]; L=start["period"]; ps=start["primes"]; S=set(map(tuple,start["initial_points"]))
    req(start["event"]=="start","start")
    G=math.gcd(2**L-1,3**L-1); R=G
    req(ps==sorted(set(ps)),"prime order")
    for p in ps:
        req(isprime(p) and R%p==0,"prime not validated")
        while R%p==0: R//=p
    req(R==1,"prime census incomplete")
    rng0=random.Random(start["seed"]); seed={(0,0)}
    while len(seed)<start["seed_size"]: seed.add((rng0.randrange(L),rng0.randrange(L)))
    req(seed==S,"seed mismatch")
    verified=[x for x in xs[1:] if x["event"]=="verified_step"]
    last=None; maxamo=0
    for i,row in enumerate(verified):
        req(row["step"]==i and row["point_count"]==len(S),"step count/size")
        m=int(row["crt_m"])
        chosen={int(p):v for p,v in row["chosen"].items()}
        req(set(chosen).issubset(ps) and all(0<v<p for p,v in chosen.items()),"chosen domain")
        req(all(m%p==chosen.get(p,0) for p in ps),"CRT mismatch")
        def hit(t):
            a,b=t
            return any((m*pow(2,a,p)*pow(3,b,p)+1)%p==0 for p in ps)
        req(all(hit(t) for t in S),"bad SAT witness")
        ce=tuple(row["added"])
        req(ce not in S and all(0<=a<L for a in ce) and not hit(ce),"bad counterexample")
        # Counts from independent incidence table; digest check first/last/mid step.
        pts=sorted(S); incidence=[[(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p for p in ps] for a,b in pts]
        groups=[sorted({row_res[j] for row_res in incidence}) for j in range(len(ps))]
        nv=sum(map(len,groups)); na=sum(math.comb(len(g),2) for g in groups)
        req((nv,na,len(S))==(row["vars"],row["amo_clauses"],row["pos_clauses"]),"bad counts")
        maxamo=max(maxamo,na)
        if i in {0,len(verified)//2,len(verified)-1}:
            ids={}; nxt=1
            for p,g in zip(ps,groups):
                for r in g:
                    ids[p,r]=nxt;nxt+=1
            z=hashlib.sha256()
            z.update(f"p cnf {nv} {na+len(S)}\n".encode())
            for ir in incidence:
                z.update((" ".join(str(ids[p,r]) for p,r in zip(ps,ir))+" 0\n").encode())
            for p,g in zip(ps,groups):
                for x,y in itertools.combinations(g,2):
                    z.update(f"{-ids[p,x]} {-ids[p,y]} 0\n".encode())
            req(z.hexdigest()==row["cnf_sha256"],"digest mismatch")
        S.add(ce); last=row
    finished=xs[-1]["event"]=="finish"
    if finished:
        req(xs[-1]["steps"]==len(verified) and xs[-1]["final_point_count"]==len(S),"final count")
        req(xs[-1]["full_grid_excluded_certified"] is False,"scope")
    return {"period":L,"validated_steps":len(verified),"final_point_count":len(S),"terminal_receipt_present":finished,"last":{k:last[k] for k in ("vars","point_count","amo_clauses","elapsed_seconds")} if last else None,"cnf_digests_recomputed":min(3,len(verified)),"max_amo":maxamo,"factor_pool_complete":True,"scope":"restricted SAT; no certified full-grid exclusion"}
if __name__=="__main__":
    print(json.dumps([replay(x) for x in sys.argv[1:]],indent=2,sort_keys=True))
