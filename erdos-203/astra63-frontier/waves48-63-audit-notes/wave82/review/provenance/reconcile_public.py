#!/usr/bin/env python3
"""Independent finite certificate and shard reconciliation at the pinned W81 commit."""
import json, math, sys, pathlib, hashlib
from fractions import Fraction
from collections import defaultdict
from itertools import combinations
import sympy as sp
base=pathlib.Path(sys.argv[1])/"erdos-203/astra63-frontier/waves48-63-audit-notes"
pub=base/"wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
paths=[pub/f"s{s}_{kind}.txt" for s in (17,18,19) for kind in ("in95_100","ge100")]
groups={}
for p in paths:
    seq=[int(x) for x in p.read_text().split()]
    if seq!=sorted(set(seq)): raise ValueError(p.name)
    groups[p.name]=set(seq)
if any(x&y for x,y in combinations(groups.values(),2)): raise ValueError("overlap")
if len(set.union(*groups.values()))!=1126: raise ValueError("union")
s62=base/"wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt"
old=set(map(int,s62.read_text().split()))
listed=groups["s19_in95_100.txt"]
if not old<=listed: raise ValueError("S19 subset")
gap=listed-old
cert=json.loads((base/"wave79/review/finite/exact_support_certificate.json").read_text())["rows"]
raw=(base/"wave80/review/finite/gmp-product-equality.tsv").read_text().splitlines()
gmp_rows=[x.split() for x in raw]
gmp={int(L):int(bits) for L,bits,v in gmp_rows if v=="EXACT_MATCH"}
if set(gmp)!=gap or len(gmp_rows)!=len(gap) or len(cert)!=len(gap) or {r["L"] for r in cert}!=gap: raise ValueError("S19 coverage")
order_map={}
total=known=residual=valuation=0
maxval=0
worst=(Fraction(0),0)
for rec in cert:
    L=rec["L"]; rows=rec["prime_powers"]
    pset={p for p,e,k in rows}
    if len(pset)!=len(rows): raise ValueError("duplicate")
    total+=len(rows)
    mass=Fraction(0)
    product=1
    for p,e,k in rows:
        if p not in order_map:
            if not sp.isprime(p): raise ValueError("composite")
            order_map[p]=math.lcm(int(sp.n_order(2,p)),int(sp.n_order(3,p)))
        if order_map[p]!=e or L%e: raise ValueError("order")
        pk=p**k
        if pow(2,L,pk)!=1 or pow(3,L,pk)!=1: raise ValueError("valuation lower")
        if pow(2,L,pk*p)==pow(3,L,pk*p)==1: raise ValueError("valuation upper")
        known+=p<=22000000
        residual+=p>22000000
        valuation+=k
        maxval=max(maxval,k)
        mass+=Fraction(1,e)
        product*=pk
    if mass>=1 or str(mass)!=rec["qTot"] or product!=int(rec["product"]) or product.bit_length()!=gmp[L] or product.bit_length()!=rec["G_bits"]: raise ValueError("product/mass")
    worst=max(worst,(mass,L))
out={"status":"PASS","group_counts":{k:len(v) for k,v in groups.items()},"disjoint_checks":15,"public_total":1126,"s19_old_count":len(old),"s19_gap_count":len(gap),"s19_gmp_pinned_matches":len(gmp),"s19_distinct_primes":len(order_map),"known":known,"residual":residual,"occurrences":total,"total_valuation":valuation,"max_valuation":maxval,"worst_mass":str(worst[0]),"worst_L":worst[1]}
if (len(gap),len(order_map),known,residual,total,valuation,maxval,str(worst[0]),worst[1])!=(85,2633,6045,36,6081,6328,6,"194447/194796",10713780):
    raise ValueError("summary")
tri=json.loads((base/"wave81/review/council/ge100_triage.json").read_text())
peer=json.loads((base/"wave81/review/council/ge100_peer.json").read_text())
if tri["census_sha256"]!=peer["digest"] or tri["prime_occurrences"]!=peer["occurrences"] or tri["prime_order_pairs_verified"]!=peer["orders"]: raise ValueError("peer digest")
for s in (17,18,19):
    t=tri["ge100"][f"s{s}_ge100"]; p=peer["shards"][str(s)]
    for a,b in ((t["total"],len(groups[f"s{s}_ge100.txt"])),(t["total"],p["count"]),(t["known_mass_ge1"],p["known_mass_ge1"]),(t["known_occurrences"],p["occurrences"]),(t["min"]["L"],p["min_L"]),(t["min"]["charge"],p["min_mass"]),(t["max"]["charge"],p["max_mass"]),(t["max"]["L"],p["max_L"])):
        if a!=b: raise ValueError("triage/peer mismatch")
out["ge100_pinned_triage_peer_matching"]={"digest":peer["digest"],"total":sum(x["count"] for x in peer["shards"].values()),"orders":peer["orders"],"occurrences":peer["occurrences"],"shards":peer["shards"]}
print(json.dumps(out,indent=2))
