#!/usr/bin/env python3
"""Check every modulus actually in the pinned root-bearing H3 cache.
The W65 candidate-prime factor support itself is a different set.
No PARI/GP dependency; reuse independently validated exact certificates.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
from collections import defaultdict
from pathlib import Path

PINS = {
    "cache": "b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd",
    "w68": "2824f240ca6e2d0ed281ef182d96d6c31cbbfec821dfdc555aac79df40fd4df0",
    "pock": "4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d",
    "pock_json": "28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd",
    "ecpp": "b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318",
    "ecpp_json": "d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e",
    "summary": "62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50",
}

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def checked_pin(path, expected):
    require(hashlib.sha256(path.read_bytes()).hexdigest() == expected,
            f"SHA256 mismatch: {path.name}")

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def inspect_cache(data):
    require(type(data) is dict and set(data)=={"tested","live"}, "bad root")
    require(len(data["tested"])==511 and len(data["live"])==218, "bad counts")
    q_by_row=defaultdict(set)
    keys=set()
    shapes={}
    projection=[]
    for row in data["tested"]:
        require(type(row) is list and len(row)==6,"bad row")
        i,shape,q,m,status,_=row
        require(all(type(x) is int for x in (i,q,m)) and 1<=i<=48 and q>2
                and 1<m<q and q%2==1,"bad row/q/m")
        require(type(shape) is list and len(shape)==4 and
                all(type(a) is int and 0<a for a in shape), "bad shape")
        require(sum(shape[:2])-2==sum(shape[2:]),"non-sharp shape")
        require(i not in shapes or shapes[i]==shape,"shape mismatch")
        shapes[i]=shape
        require((i,q,m) not in keys,"duplicate pair")
        keys.add((i,q,m))
        q_by_row[i].add(q)
        require(type(status) is str,"status")
        if not status.startswith("W"):
            projection.append(row)
    require(set(q_by_row)==set(range(1,49)) and projection==data["live"],"bad projection")
    Q=set().union(*q_by_row.values())
    require(len(Q)==155 and sum(len(qs) for qs in q_by_row.values())==269,"bad modulus count")
    return Q,q_by_row

def main():
    parser=argparse.ArgumentParser()
    for arg in PINS:
        parser.add_argument(arg,type=Path)
    a=parser.parse_args()
    for k,pin in PINS.items():
        checked_pin(getattr(a,k),pin)
    print("PINS: 7/7 PASS")
    w68=load_module(a.w68,"w68")
    pock=load_module(a.pock,"pock")
    ecpp=load_module(a.ecpp,"ecpp")
    Q,by=inspect_cache(json.loads(a.cache.read_text()))
    small={q for q in Q if q<2**64}
    large=Q-small
    require(len(small)==137 and len(large)==18,"threshold count mismatch")
    for q in small:
        require(w68.is_prime_det_lt_2_64(q) and pock.deterministic_mr64(q),
                f"MR64 failure: {q}")
    print(f"MR64 two implementations {len(small)}/{len(small)} PASS")
    certs=json.loads(a.pock_json.read_text())
    cert=json.loads(a.ecpp_json.read_text(),object_pairs_hook=ecpp.unique_pairs_hook)
    E=int(cert["prime_decimal"])
    P=set(certs["proved"])
    require(large==P|{E} and E not in P and len(P)==17,"large target mismatch")
    checked=set()
    for n in P:
        pock.check_certificate(n,certs["certificates"],checked)
    print(f"Pocklington: {len(P)}/17 PASS, {len(checked)} recursive nodes")
    proof=ecpp.verify_ecpp_cert(cert)
    require(proof["links"]==23,"ECPP link count")
    print(f"ECPP: {proof}")
    print(f"Exact target set: {len(Q)}/155 tested moduli PRIME")
    with a.summary.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    total=sum(int(r["bad_prime_count"]) for r in rows)
    tested=sum(len(qs) for qs in by.values())
    missing_max=[(r["idx"],r["max_bad_prime"]) for r in rows if int(r["max_bad_prime"]) not in by[int(r["idx"])]]
    print(f"Scope: {tested} distinct (row,q) root-bearing incidences vs {total} candidate incidences in W65 summary; {total-tested} not represented by root-bearing cache.")
    print(f"Row maxima not represented by cache: {missing_max}")
    # Scoped negative controls, no bare asserts.
    composites=[4,9,341,561,3215031751,341550071728321,3825123056546413051]
    for n in composites:
        require(not w68.is_prime_det_lt_2_64(n) and not pock.deterministic_mr64(n),f"composite accepted {n}")
    print(f"Composite tests {len(composites)}/{len(composites)} rejected")
    print("Issue #4 remains OPEN: no all-support factorization or geometry completeness proof.")

if __name__=="__main__":
    main()
