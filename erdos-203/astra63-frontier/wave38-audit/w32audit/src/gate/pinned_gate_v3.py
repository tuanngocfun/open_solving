#!/usr/bin/env python3
"""Exact snapshot gate and normalized row arithmetic checker; not a theorem prover."""
import argparse
import hashlib
import json
import os
import re
import stat
from math import isqrt
from pathlib import Path

S = 10**24
MANIFEST = "SHA256SUMS.txt"
MAX_BYTES = 64 * 1024 * 1024
DIGEST = re.compile(r"[0-9a-f]{64}")
KEY = re.compile(r"[a-zA-Z0-9_]+")
PART = re.compile(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*")
INTEGER = re.compile(r"0|-?[1-9][0-9]*")
FAMILY = {"raw_occupancy":"raw_occupancy", "I_p":"q_1_minus_v_I",
          "q_1_minus_v_I":"q_1_minus_v_I", "w_p":"w_p"}
KERNEL = {"row_support_B0B1","row_support_C1C2","dft_ball_verified"}
PRIOR = {"model_b_restored","support_aware_lp","exact_bbmst_profile"}

class Reject(ValueError): pass

def require(ok, msg):
    if not ok:
        raise Reject(msg)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def file_bytes(path):
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    with os.fdopen(fd, "rb") as f:
        st = os.fstat(f.fileno())
        require(stat.S_ISREG(st.st_mode) and st.st_nlink == 1 and st.st_size <= MAX_BYTES,
                f"not a bounded, nonlinked regular file: {path}")
        data = f.read(MAX_BYTES + 1)
        require(len(data) <= MAX_BYTES, "size limit")
    return data

def path_name(name):
    require(type(name) is str and all(PART.fullmatch(p) for p in name.split("/")),
            f"noncanonical relative path: {name!r}")
    require(name != MANIFEST, "manifest cannot list itself")
    return name

def manifest_entries(raw):
    require(raw.endswith(b"\n") and b"\r" not in raw, "manifest requires canonical LF")
    try:
        lines = raw.decode("ascii")[:-1].split("\n")
    except UnicodeError as exc: raise Reject("non-ASCII manifest") from exc
    out = {}
    for line in lines:
        m = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        require(m is not None, "invalid manifest line")
        h, name = m.groups()
        path_name(name)
        require(name not in out, "duplicate manifest path")
        out[name] = h
    require(bool(out), "empty manifest")
    return out

def inventory(root):
    require(root.is_dir() and not root.is_symlink(), "invalid root")
    files, dirs = set(), set()
    def walk(p, prefix=""):
        for e in os.scandir(p):
            name = prefix + e.name
            require(not e.is_symlink(), f"symlink: {name}")
            if e.is_dir(follow_symlinks=False):
                path_name(name)
                dirs.add(name)
                walk(e.path, name+"/")
            else:
                require(e.is_file(follow_symlinks=False), f"nonregular file: {name}")
                if name != MANIFEST: path_name(name)
                files.add(name)
    walk(root)
    return files, dirs

def snapshot(root, expected_manifest_sha256):
    """Trusted pin MUST be supplied from outside snapshot, not minted after modification."""
    root = Path(root)
    require(type(expected_manifest_sha256) is str and DIGEST.fullmatch(expected_manifest_sha256),
            "missing/noncanonical external manifest pin")
    require(not any(p.is_symlink() for p in (root, *root.parents)), "symlink in root path")
    raw = file_bytes(root / MANIFEST)
    require(digest(raw) == expected_manifest_sha256, "external manifest pin mismatch")
    entries = manifest_entries(raw)
    files, dirs = inventory(root)
    require(files == set(entries) | {MANIFEST}, f"file inventory mismatch: {files ^ (set(entries)|{MANIFEST})}")
    expected_dirs = {"/".join(n.split("/")[:i]) for n in entries for i in range(1,len(n.split("/")))}
    require(dirs == expected_dirs, "directory inventory mismatch")
    result = {}
    for name, h in entries.items():
        raw = file_bytes(root / name)
        require(digest(raw) == h, f"file hash mismatch: {name}")
        result[name] = raw
    return result

def integer(x, where="integer"):
    if type(x) is int:
        return x
    require(type(x) is str and INTEGER.fullmatch(x), f"{where}: noncanonical integer")
    return int(x,10)

def strict_json(raw):
    def pairs(items):
        ans = {}
        for k,v in items:
            require(KEY.fullmatch(k) is not None, f"noncanonical key: {k!r}")
            require(k not in ans, f"duplicate key: {k}")
            ans[k] = v
        return ans
    def bad(x): raise Reject(f"float/nonfinite forbidden: {x}")
    def readint(x): return integer(x)
    try:
        return json.loads(raw.decode("utf-8"),object_pairs_hook=pairs,
                          parse_float=bad, parse_constant=bad, parse_int=readint)
    except (UnicodeError, json.JSONDecodeError, RecursionError) as exc:
        raise Reject(f"invalid JSON: {exc}") from exc

def keys(x, expected, label, optional=()):
    require(type(x) is dict and set(expected) <= set(x) <= set(expected)|set(optional), f"{label}: schema")

def prime(q):
    return 2 <= q <= 15173 and all(q%d for d in range(2,isqrt(q)+1))

ROW_FIELDS = ("q","kernel_type","prior_cap_model","moment_weight_type","family_label",
              "dmax_declared","dmax_used","old_S","new_S","delta_S","status")
ROW_INT = {"q","dmax_declared","dmax_used","old_S","new_S","delta_S"}

def normalize_row(row):
    keys(row, ROW_FIELDS, "row")
    return {k:integer(v,k) if k in ROW_INT else v for k,v in row.items()}

def validate(doc, contract):
    keys(doc, ("schema_version","scale_S","moment_weight_type","family_label","rows","summary"),"result")
    keys(contract, ("path","moment_weight_type","family_label","dmax","rows"),"trusted result contract")
    moment,family = contract["moment_weight_type"],contract["family_label"]
    require(type(moment) is str and type(family) is str and FAMILY.get(family)==moment,"contract moment/family")
    require(doc["moment_weight_type"]==moment and doc["family_label"]==family,"moment/family mismatch")
    require(integer(doc["schema_version"])==2 and integer(doc["scale_S"])==S, "schema/scale mismatch")
    dmax=integer(contract["dmax"]); require(dmax>0,"invalid pinned dmax")
    require(type(doc["rows"]) is list and type(contract["rows"]) is list and bool(doc["rows"]),"rows missing")
    rows = [normalize_row(r) for r in doc["rows"]]
    pinned = [normalize_row(r) for r in contract["rows"]]
    require(rows == pinned, "row anchor mismatch (including q order, model, provenance and bounds)")
    seen=set(); total=pass_total=passes=0
    for r in rows:
        q=r["q"]
        require(prime(q) and q not in seen,"nonprime/duplicate q")
        seen.add(q)
        require(r["kernel_type"] in KERNEL and r["prior_cap_model"] in PRIOR,"unapproved law")
        require(r["moment_weight_type"]==moment and r["family_label"]==family,"row moment/family")
        require(r["dmax_declared"]==dmax==r["dmax_used"],"declared/used dmax mismatch")
        require(min(r["old_S"],r["new_S"])>=0,"negative bound")
        d=r["new_S"]-r["old_S"]
        require(d==r["delta_S"],"delta mismatch")
        require(r["status"]==("PASS" if d<0 else "NO-GO"),"wrong disposition")
        total+=d
        if d<0: pass_total+=d; passes+=1
    summary=doc["summary"]
    keys(summary,("sum_delta_S","pass_only_sum_delta_S","pass_count","row_count"),"summary")
    observed={k:integer(v,k) for k,v in summary.items()}
    require(observed=={"sum_delta_S":total,"pass_only_sum_delta_S":pass_total,
                       "pass_count":passes,"row_count":len(rows)},"summary arithmetic mismatch")
    return moment,seen,pass_total

def verify_results(root, policy_path, trusted_policy_sha256):
    """Trust policy bytes AND reviewed producer snapshot, never arbitrary source analysis."""
    policy_path=Path(policy_path)
    require(not Path(root).resolve() in policy_path.resolve().parents,"policy must be external to snapshot")
    raw=file_bytes(policy_path)
    require(digest(raw)==trusted_policy_sha256,"external policy pin mismatch")
    p=strict_json(raw)
    keys(p,("manifest_sha256","inventory","results"),"policy")
    f=snapshot(root,p["manifest_sha256"])
    require(type(p["inventory"]) is list and len(set(p["inventory"]))==len(p["inventory"])
            and set(p["inventory"])==set(f),"trusted inventory mismatch")
    require(type(p["results"]) is list and bool(p["results"]),"result contracts missing")
    seen_files=set(); by_moment={}; pass_total={}
    for c in p["results"]:
        require(type(c) is dict,"result contract not object")
        name=path_name(c.get("path"))
        require(name in f and name.lower().endswith(".json") and name not in seen_files,"bad result path")
        seen_files.add(name)
        moment,qs,delta=validate(strict_json(f[name]),c)
        previously=by_moment.setdefault(moment,set())
        require(not previously & qs,"duplicate q across same-moment files")
        previously.update(qs); pass_total[moment]=pass_total.get(moment,0)+delta
    require(seen_files=={n for n in f if n.lower().endswith(".json")},"unclassified JSON")
    return {m:{"q_count":len(qs),"pass_only_sum_delta_S":pass_total[m]} for m,qs in by_moment.items()}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("snapshot"); a.add_argument("root");a.add_argument("manifest_pin")
    b=sub.add_parser("results"); b.add_argument("root");b.add_argument("policy");b.add_argument("policy_pin")
    args=p.parse_args()
    try:
        if args.mode=="snapshot":
            f=snapshot(args.root,args.manifest_pin)
            print("SNAPSHOT_INTEGRITY_ONLY: PASS",len(f))
        else:
            print("PINNED_RESULT_ARITHMETIC_ONLY: PASS",json.dumps(verify_results(args.root,args.policy,args.policy_pin),sort_keys=True))
    except (Reject,OSError,TypeError,ValueError,KeyError) as exc:
        p.exit(1,f"REJECT: {exc}\n")

if __name__=="__main__":
    main()
