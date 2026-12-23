#!/usr/bin/env python3
"""Independently reconstruct reported arithmetic only, not source theorem."""
import json, hashlib, sys
from pathlib import Path
S=10**24
BASE_P=988474967898664818109913
BASE_G=2323833265210098180870209
DELTAS=(("q29 four-divisor",-10521218496025748999,-10521218496025748999),
("other four-divisor + mid geometry",-60735114308277383186,-184487875387085547802),
("q11/q23 LP",-17066873862766643344599,-17066873862766643344599),
("variable delta",0,-171945751473260959921391))
def need(c,m):
    if not c: raise ValueError(m)
def pairs(x):
    d={}
    for k,v in x:
        need(k not in d,"duplicate key "+k)
        d[k]=v
    return d
def main(p):
    raw=p.read_bytes();d=json.loads(raw,object_pairs_hook=pairs)
    need(d["scale_S"]==str(S),"scale")
    need(d["w29_30_audited_baseline"]==dict(prefix_q_le_97_S=str(BASE_P),global_S=str(BASE_G)),"baseline")
    tiers=d["tiers"]; need(len(tiers)==5,"tier count")
    P,G=BASE_P,BASE_G
    for i,t in enumerate(tiers):
        if i:
            name,dp,dg=DELTAS[i-1]; P+=dp; G+=dg
            print(name, "ARITHMETIC ONLY; independent producer evidence required")
        need(t["prefix_S"]==str(P) and t["global_S"]==str(G),"tier sum")
        print(i,P,G)
    need(sum(map(int,d["q101_131_discrepancy_resolved"]["row_floors_S"]))==77985535881669436064,"7 rows")
    # Claimed count 49,908 in narrative is not reproduced by stock main: 5000 total.
    print("Source SHA256",hashlib.sha256(raw).hexdigest())
    print("Arithmetic PASS; no new global theorem certified here.")
if __name__=="__main__": main(Path(sys.argv[1]))
