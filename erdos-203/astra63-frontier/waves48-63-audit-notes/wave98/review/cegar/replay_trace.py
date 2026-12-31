"""Offline replay for compact trace JSON, needing only Python stdlib."""
import json,math,hashlib,sys,pathlib
for fn in sys.argv[1:]:
    d=json.loads(pathlib.Path(fn).read_text()); run=d["run"]; L=run["period"]
    primes=d["primes"]; points=[tuple(v) for v in d["initial_points"]]
    G=math.gcd(2**L-1,3**L-1)
    rem=G
    if primes!=sorted(set(primes)): raise ValueError("prime set")
    for p in primes:
        if p<2 or any(p%v==0 for v in range(2,math.isqrt(p)+1)) or rem%p!=0: raise ValueError("prime pool")
        while rem%p==0: rem//=p
    if rem!=1: raise ValueError("incomplete pool")
    covered_checks=0; uncovered_checks=0
    if len(set(points))!=len(points) or not all(0<=x<L and 0<=y<L for x,y in points): raise ValueError("initial points")
    for r in d["trace"]:
        m=int(r["m"]); chosen=r["residues"]
        if len(chosen)!=len(primes) or any(m%p!=v for p,v in zip(primes,chosen)): raise ValueError("CRT")
        for x,y in points:
            if not any((m*pow(2,x,p)*pow(3,y,p)+1)%p==0 for p in primes): raise ValueError("coverage")
            covered_checks+=1
        if r["added"] is not None:
            x,y=r["added"]
            if not(0<=x<L and 0<=y<L) or (x,y) in points or any((m*pow(2,x,p)*pow(3,y,p)+1)%p==0 for p in primes): raise ValueError("uncovered")
            points.append((x,y));uncovered_checks+=1
    if len(d["trace"])!=run["verified_sat_witnesses"] or uncovered_checks!=run["verified_uncovered_points"] or len(points)!=run["final_point_count"]: raise ValueError("counts")
    digest=hashlib.sha256(json.dumps(sorted(points),separators=(",",":"),sort_keys=True).encode()).hexdigest()
    if digest!=run["terminal_points_sha256"]: raise ValueError("digest")
    cnts=[len({(-pow((pow(2,x,p)*pow(3,y,p))%p,-1,p))%p for x,y in points}) for p in primes]
    sizes=run["terminal_encoding_sizes"]
    if any(s["primary_vars"]!=sum(cnts) or s["total_clauses"]!=len(points)+s["amo_clauses"] for s in sizes.values()): raise ValueError("sizes")
    if sizes["pairwise"]["amo_clauses"]!=sum(k*(k-1)//2 for k in cnts): raise ValueError("pairwise clauses")
    print(json.dumps({"period":L,"sat_witnesses":len(d["trace"]),"covered_point_checks":covered_checks,"uncovered_checks":uncovered_checks,"terminal_points":len(points),"gcd_bits":G.bit_length(),"complete_pool":len(primes),"terminal_digest":digest,"status":"PASS"}))
