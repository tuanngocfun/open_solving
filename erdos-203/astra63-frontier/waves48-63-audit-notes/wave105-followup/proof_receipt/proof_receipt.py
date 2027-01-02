#!/usr/bin/env python3
"""Bounded, exact proof receipt for finite-grid covers; no production release claim."""
import argparse
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

SCHEMA = "finite_grid_bounded_external_order_v1"
MAX_PERIOD = 4096
MAX_ORDER = 300
MAX_PRIME = 100_000_000
MAX_GRID_POINTS = 2500
MAX_GRID_DIMENSION = 2500
MAX_STATES = 100_000
MAX_WORK = 50_000_000
MAX_INPUT_BYTES = 2_000_000
KEYS = {"schema", "period", "base_factors", "order_cap", "order_census",
        "external_min_exclusive", "centers", "grid", "K", "claimed_bound"}

class Reject(ValueError):
    pass

def require(ok, code):
    if not ok:
        raise Reject(code)

def integer(x, low, high, code):
    require(type(x) is int and low <= x <= high, code)
    return x

def exact_keys(obj, keys, code):
    require(type(obj) is dict and set(obj) == keys, code)

def prime(p):
    if p < 2 or p > MAX_PRIME:
        return False
    if p % 2 == 0:
        return p == 2
    return all(p % d for d in range(3, math.isqrt(p)+1, 2))

def factors_for_period(L, pairs):
    require(type(pairs) is list and len(pairs) <= 4096, "FACTOR_LIST")
    g = math.gcd((1 << L)-1, 3**L-1)
    support = set()
    remain = g
    prev = 1
    for pair in pairs:
        require(type(pair) is list and len(pair) == 2, "FACTOR_PAIR")
        p = integer(pair[0], 2, MAX_PRIME, "PRIME_LIMIT")
        v = integer(pair[1], 1, L, "VALUATION")
        require(p > prev and prime(p), "PRIME_OR_ORDER")
        prev = p
        for _ in range(v):
            require(remain % p == 0, "FACTOR_NOT_DIVISOR")
            remain //= p
        support.add(p)
    require(remain == 1, "INCOMPLETE_GCD_SUPPORT")
    return support

def verify(r):
    exact_keys(r, KEYS, "SCHEMA_KEYS")
    require(r["schema"] == SCHEMA, "SCHEMA_VERSION")
    L = integer(r["period"], 1, MAX_PERIOD, "PERIOD_LIMIT")
    M = integer(r["order_cap"], 1, MAX_ORDER, "ORDER_CAP")
    lower = integer(r["external_min_exclusive"], 0, MAX_PRIME, "PRIME_CUTOFF")
    base = factors_for_period(L, r["base_factors"])
    rows = r["order_census"]
    require(type(rows) is list and len(rows)==M,"CENSUS_LENGTH")
    pool = set()
    for e,row in enumerate(rows, 1):
        exact_keys(row, {"e","factors"}, "CENSUS_ROW_KEYS")
        require(type(row["e"]) is int and row["e"] == e, "CENSUS_ORDER")
        pool |= factors_for_period(e, row["factors"])
    external = sorted(p for p in pool-base if p>lower)
    K = integer(r["K"],0,MAX_PRIME,"K_TYPE")
    require(len(external)<=K,"K_PREMISE_FALSE")
    grid=r["grid"]
    require(type(grid) is list and len(grid)==2,"GRID_SHAPE")
    amax=integer(grid[0],1,MAX_GRID_DIMENSION,"GRID_DIMENSION")
    bmax=integer(grid[1],1,MAX_GRID_DIMENSION,"GRID_DIMENSION")
    n=amax*bmax
    require(n<=MAX_GRID_POINTS,"GRID_LIMIT")
    centers=r["centers"]
    require(type(centers) is list and len(centers)<=8,"CENTER_LIST")
    require(all(type(c) is int for c in centers),"CENTER_TYPE")
    require(centers==sorted(set(centers)) and set(centers)<=base,"CENTER_SUPPORT")
    states=math.prod(centers)
    require(states<=MAX_STATES and states*n*max(1,len(base)+len(external))<=MAX_WORK,
            "WORK_LIMIT")
    declared=integer(r["claimed_bound"],0,MAX_WORK+MAX_GRID_POINTS,"BOUND_TYPE")
    # Precompute exact modular values for every prime and every finite-grid point.
    primes=sorted(base | set(external))
    residues={}
    for p in primes:
        residues[p]=[(pow(2,a,p)*pow(3,b,p))%p for a in range(amax) for b in range(bmax)]
    leaves=[p for p in primes if p not in centers]
    best=-1
    witness=None
    checked=0
    for chosen in itertools.product(*(range(c) for c in centers)):
        remaining=[i for i in range(n) if all(residues[p][i]!=s
                    for p,s in zip(centers,chosen))]
        value=n-len(remaining)
        value+=sum(max(Counter(residues[p][i] for i in remaining).values(),default=0)
                   for p in leaves)
        if value>best:
            best,witness=value,list(chosen)
        checked+=1
    require(checked==states,"STATE_COUNT")
    require(best==declared,"BOUND_MISMATCH")
    return {"status":"STRICT_EXCLUSION" if best<n else "INCONCLUSIVE",
            "scope":"base support of gcd(2^L-1,3^L-1) plus external primes with p>lower and joint order <= M",
            "period":L,"grid":grid,"order_cap":M,"external_min_exclusive":lower,
            "base_primes":sorted(base),"bounded_order_primes":sorted(pool),
            "external_primes":external,"external_count":len(external),"K":K,
            "K_proved_by_complete_census":True,"center_states":checked,
            "bound":best,"grid_points":n,"maximizer":witness,
            "actual_cover_asserted":False,"global_erdos203_proof":False}

def no_duplicate_keys(pairs):
    d={}
    for k,v in pairs:
        require(k not in d,"DUPLICATE_JSON_KEY")
        d[k]=v
    return d

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("receipt",type=Path)
    args=parser.parse_args()
    try:
        with args.receipt.open("rb") as f:
            raw=f.read(MAX_INPUT_BYTES+1)
        require(len(raw)<=MAX_INPUT_BYTES,"INPUT_LIMIT")
        data=json.loads(raw,object_pairs_hook=no_duplicate_keys)
        result=verify(data)
        result["receipt_sha256"]=hashlib.sha256(raw).hexdigest()
        print(json.dumps(result,indent=2))
        return 0
    except (Reject, OSError, UnicodeError, json.JSONDecodeError, RecursionError, ValueError) as exc:
        print(json.dumps({"status":"REJECT","reason":str(exc)}))
        return 1

if __name__ == "__main__":
    raise SystemExit(main())
