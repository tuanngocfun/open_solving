#!/usr/bin/env python3
"""Validate the historical W66 cache; never infer geometry from old status tags."""
import argparse
from collections import Counter
import hashlib
import json
import re
from pathlib import Path

PIN="b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd"
LIVE_COUNTS={"LIVE_LOW_RK1":172,"LIVE_LOW_RK3":2,"LIVE_LOW_RK4":22,
             "LIVE_Q_ZERO":2,"LIVE_W4_FREE":6,"LIVE_W6_SURV":14}

def require(c,m):
    if not c:
        raise ValueError(m)

def unique_pairs_hook(pairs):
    result={}
    for key,value in pairs:
        require(key not in result,f"duplicate key {key}")
        result[key]=value
    return result

def bad_constant(s):
    raise ValueError(f"non-JSON constant {s}")

def load_pinned_cache(path,expected_sha256=PIN):
    require(type(expected_sha256) is str and re.fullmatch("[0-9a-f]{64}",expected_sha256) is not None,"bad trusted SHA-256")
    p=Path(path)
    require(p.is_file(),"missing/not a regular file")
    raw=p.read_bytes()
    require(hashlib.sha256(raw).hexdigest()==expected_sha256,"cache SHA-256 mismatch")
    data=json.loads(raw.decode("utf-8"),object_pairs_hook=unique_pairs_hook,parse_constant=bad_constant)
    require(type(data) is dict and set(data)=={"tested","live"},"wrong cache root")
    tested,live=data["tested"],data["live"]
    require(type(tested) is list and len(tested)==511,"wrong tested count")
    require(type(live) is list and len(live)==218,"wrong LIVE count")
    shapes={}
    keys=set()
    expected_live=[]
    for entry in tested:
        require(type(entry) is list and len(entry)==6,"wrong W66 entry shape")
        idx,shape,q,m,status,dets=entry
        require(type(idx) is int and 1<=idx<=48,"invalid row id")
        require(type(shape) is list and len(shape)==4 and all(type(x) is int and x>0 for x in shape),"invalid sharp tuple")
        a,b,c,d=shape
        require(c+d==a+b-2,"not sharp")
        require(idx not in shapes or shapes[idx]==shape,"inconsistent row shape")
        shapes[idx]=shape
        require(type(q) is int and q>2 and q%2==1 and type(m) is int and 1<m<q,"invalid field/slope")
        require((idx,q,m) not in keys,"duplicate row/q/m")
        keys.add((idx,q,m))
        require(type(status) is str and (status.startswith("W") or status in LIVE_COUNTS),"invalid historical status")
        require(type(dets) is str,"invalid status detail")
        if not status.startswith("W"):
            expected_live.append(entry)
    require(set(shapes)==set(range(1,49)),"wrong row ids")
    require(live==expected_live,"LIVE rows not the exact historical projection of tested")
    require(Counter(e[4] for e in live)==LIVE_COUNTS,"historical LIVE count mismatch")
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    args=p.parse_args()
    data=load_pinned_cache(args.cache)
    print("PASS: exact anchored W66-format cache:",len(data["tested"]),"tested",len(data["live"]),"historical LIVE; no geometric proof asserted")

if __name__=="__main__":
    main()
