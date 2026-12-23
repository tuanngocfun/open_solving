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

DIR_FLAGS = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC
FILE_FLAGS = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK | os.O_CLOEXEC

def identity(st):
    return (st.st_dev, st.st_ino)

def stamp(st):
    return (st.st_dev, st.st_ino, st.st_mode, st.st_nlink,
            st.st_size, st.st_mtime_ns, st.st_ctime_ns)

def open_directory_chain(path):
    """No-follow at every component; returned fd anchors the target directory."""
    p = Path(path)
    require(".." not in p.parts, "parent traversal in root/policy path")
    fd = os.open("/" if p.is_absolute() else ".", DIR_FLAGS)
    ancestors = [identity(os.fstat(fd))]
    try:
        for component in (p.parts[1:] if p.is_absolute() else p.parts):
            child = os.open(component, DIR_FLAGS, dir_fd=fd)
            os.close(fd)
            fd = child
            ancestors.append(identity(os.fstat(fd)))
        return fd, ancestors
    except BaseException:
        os.close(fd)
        raise

def read_file_at(fd, name):
    """Read bounded single-link regular bytes, never a followed symlink."""
    child = os.open(name, FILE_FLAGS, dir_fd=fd)
    with os.fdopen(child, "rb") as f:
        before = os.fstat(f.fileno())
        require(stat.S_ISREG(before.st_mode) and before.st_nlink == 1 and before.st_size <= MAX_BYTES,
                f"not a bounded, nonlinked regular file: {name}")
        data = f.read(MAX_BYTES + 1)
        after = os.fstat(f.fileno())
        require(len(data) == before.st_size <= MAX_BYTES and stamp(before)==stamp(after),
                f"size/stability mismatch: {name}")
    require(stamp(os.stat(name, dir_fd=fd, follow_symlinks=False))==stamp(after),
            f"path changed during read: {name}")
    return data

def file_bytes(path):
    p=Path(path)
    fd,_ = open_directory_chain(p.parent)
    try:
        return read_file_at(fd,p.name)
    finally:
        os.close(fd)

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

def snapshot_fd(root_fd, expected_manifest_sha256):
    """An authenticated in-memory byte map, not a lease on a mutable path.

    Directory descriptors prevent path redirection. Pre/post metadata checks
    detect many concurrent changes, but are not an atomic filesystem snapshot.
    Never execute later files by pathname on the strength of this check.
    """
    require(type(expected_manifest_sha256) is str and DIGEST.fullmatch(expected_manifest_sha256),
            "missing/noncanonical external manifest pin")
    before_root = stamp(os.fstat(root_fd))
    raw = read_file_at(root_fd, MANIFEST)
    require(digest(raw) == expected_manifest_sha256, "external manifest pin mismatch")
    entries = manifest_entries(raw)
    expected_dirs = {"/".join(n.split("/")[:i]) for n in entries for i in range(1,len(n.split("/")))}
    # Precompute bounded-depth expected tree from trusted manifest.
    require(all(len(n.split("/")) <= 64 for n in entries), "directory depth limit")
    expected_names = {}
    for n in set(entries) | expected_dirs | {MANIFEST}:
        parent,_,leaf = n.rpartition("/")
        expected_names.setdefault(parent,set()).add(leaf)
    result = {}
    def walk(fd, prefix=""):
        before = stamp(os.fstat(fd))
        names = set(os.listdir(fd))
        require(names == expected_names.get(prefix,set()), f"directory inventory mismatch: {prefix!r}")
        for leaf in sorted(names):
            n = prefix + "/" + leaf if prefix else leaf
            if n in expected_dirs:
                child = os.open(leaf,DIR_FLAGS,dir_fd=fd)
                try:
                    walk(child,n)
                    require(identity(os.fstat(child)) == identity(os.stat(leaf,dir_fd=fd,follow_symlinks=False)),
                            f"directory replaced during walk: {n}")
                finally:
                    os.close(child)
            elif n == MANIFEST:
                require(read_file_at(fd,leaf) == raw, "manifest changed")
            else:
                data = read_file_at(fd,leaf)
                require(digest(data)==entries[n], f"file hash mismatch: {n}")
                result[n]=data
        require(before == stamp(os.fstat(fd)) and names == set(os.listdir(fd)),
                f"directory changed during walk: {prefix!r}")
    walk(root_fd)
    require(before_root == stamp(os.fstat(root_fd)), "root directory changed")
    require(set(result)==set(entries), "inventory mismatch")
    return result

def snapshot(root, expected_manifest_sha256):
    """Trusted pin MUST be supplied from outside snapshot."""
    fd,_ = open_directory_chain(root)
    try:
        return snapshot_fd(fd,expected_manifest_sha256)
    finally:
        os.close(fd)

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
    root_fd,_ = open_directory_chain(root)
    try:
        policy_fd, ancestors = open_directory_chain(policy_path.parent)
        try:
            require(identity(os.fstat(root_fd)) not in ancestors and
                    not (Path(root).absolute() in policy_path.absolute().parents),
                    "policy must be external to snapshot")
            raw=read_file_at(policy_fd,policy_path.name)
        finally:
            os.close(policy_fd)
        require(digest(raw)==trusted_policy_sha256,"external policy pin mismatch")
        p=strict_json(raw)
        keys(p,("manifest_sha256","inventory","results"),"policy")
        f=snapshot_fd(root_fd,p["manifest_sha256"])
    finally:
        os.close(root_fd)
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
