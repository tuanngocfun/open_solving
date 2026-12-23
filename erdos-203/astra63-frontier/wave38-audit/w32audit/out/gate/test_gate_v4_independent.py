#!/usr/bin/env python3
"""Deterministic tests of snapshot/path behavior; no untrusted file execution."""
import hashlib, importlib.util, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
from unittest.mock import patch
from pinned_gate_v4 import snapshot, verify_results, Reject, strict_json

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("stock_v3",HERE/"pinned_gate_v3_original.py")
v3=importlib.util.module_from_spec(spec); spec.loader.exec_module(v3)
import pinned_gate_v4 as v4

def sha(b): return hashlib.sha256(b).hexdigest()
def manifest(root,d):
    data="".join(f"{sha(v)}  {k}\n" for k,v in sorted(d.items())).encode()
    (root/"SHA256SUMS.txt").write_bytes(data); return sha(data)
def fixture(root):
    root.mkdir(); (root/"nested").mkdir()
    data={"nested/p.txt":b"authenticated content\n"}
    (root/"nested/p.txt").write_bytes(data["nested/p.txt"])
    return data,manifest(root,data)

tests=[]
def check(name,fn,accept):
    try: ret=fn(); got=True
    except (Reject,v3.Reject,OSError,ValueError,TypeError,KeyError): got=False
    if got!=accept: raise RuntimeError(f"{name}: expected {accept} got {got}")
    tests.append((name,"accepted" if got else "rejected"))
    print(name,"PASS",tests[-1][-1])

with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp); root=t/"bundle"
    d,pin=fixture(root)
    check("positive byte map",lambda: snapshot(root,pin)==d,True)
    if snapshot(root,pin)!=d: raise RuntimeError("bad byte map")
    cmd=[sys.executable,"-BO",str(HERE/"pinned_gate_v4.py"),"snapshot",str(root),pin]
    r=subprocess.run(cmd,capture_output=True,text=True)
    if r.returncode!=0 or "SNAPSHOT_INTEGRITY_ONLY: PASS 1" not in r.stdout:
       raise RuntimeError(r)
    tests.append(("real CLI positive","accepted")); print("real CLI positive PASS")

    link=t/"link";link.symlink_to(t,target_is_directory=True)
    check("root ancestor symlink",lambda:snapshot(link/"bundle",pin),False)
    check("dotdot disallowed",lambda:snapshot(root/"nested/..",pin),False)
    check("escaped duplicate key",lambda:strict_json(b'{"q":1,"\\u0071":1}'),False)
    check("BOM",lambda:strict_json(b'\xef\xbb\xbf{}'),False)
    check("unicode-key ambiguity",lambda:strict_json(b'{"q":1,"q\\u200b":1}'),False)
    check("numeric exponent",lambda:strict_json(b'{"q":1e2}'),False)
    check("negative zero",lambda:strict_json(b'{"q":-0}'),False)
    check("malformed UTF8",lambda:strict_json(b'{"a":"\xff"}'),False)

    # A directory switch after stock inventory succeeds even if leaf is regular.
    old=t/"race-old"; data,oldpin=fixture(old)
    twin=t/"twin"; twin.mkdir(); (twin/"p.txt").write_bytes(data["nested/p.txt"])
    old_inventory=v3.inventory
    def switch_after_inventory(p):
        result=old_inventory(p)
        (old/"nested").rename(t/"old_saved")
        (old/"nested").symlink_to(twin,target_is_directory=True)
        return result
    with patch.object(v3,"inventory",switch_after_inventory):
        check("V3 accepts intermediate symlink inserted after inventory (known race)",lambda:v3.snapshot(old,oldpin),True)

    # Same attack after V4's root manifest read; no-follow dir open rejects it.
    new=t/"race-new";data,newpin=fixture(new)
    old_read=v4.read_file_at
    once=[False]
    def switch_after_manifest(fd,name):
        data=old_read(fd,name)
        if name=="SHA256SUMS.txt" and not once[0]:
            once[0]=True
            (new/"nested").rename(t/"new_saved")
            (new/"nested").symlink_to(twin,target_is_directory=True)
        return data
    with patch.object(v4,"read_file_at",switch_after_manifest):
        check("V4 rejects intermediate symlink introduced during read",lambda:snapshot(new,newpin),False)
    if not once[0]: raise RuntimeError("race never triggered")

    extra=t/"extra";data,extrapin=fixture(extra)
    changed=[False]
    def add_after_manifest(fd,name):
        data=old_read(fd,name)
        if name=="SHA256SUMS.txt" and not changed[0]:
            changed[0]=True
            (extra/"unlisted").write_bytes(b"new")
        return data
    with patch.object(v4,"read_file_at",add_after_manifest):
        check("V4 rejects file inserted after manifest",lambda:snapshot(extra,extrapin),False)
    if not changed[0]: raise RuntimeError("race never triggered")

    # Single-link, bounded regular file only. No contents of these pseudo-files read.
    fifo=t/"fifo";data,fifopin=fixture(fifo);(fifo/"nested/p.txt").unlink()
    os.mkfifo(fifo/"nested/p.txt")
    check("FIFO rejected without blocking",lambda:snapshot(fifo,fifopin),False)
    hard=t/"hard";data,hardpin=fixture(hard)
    (hard/"nested/p.txt").unlink();os.link(root/"nested/p.txt",hard/"nested/p.txt")
    check("hard-linked leaf",lambda:snapshot(hard,hardpin),False)
    (hard/"nested/p.txt").unlink()
    # If policy path aliases a parent via symlink, V4 refuses even with valid hash.
    p=t/"policy";p.write_bytes(b"{}")
    check("policy ancestor symlink",lambda:verify_results(root,link/"policy",sha(b"{}")),False)
    inside=root/"policy";inside.write_bytes(b"{}")
    check("policy inside snapshot",lambda:verify_results(root,inside,sha(b"{}")),False)
    inside.unlink()

    # Explicitly check returned byte map unchanged after later path mutation:
    result=snapshot(root,pin); (root/"nested/p.txt").write_bytes(b"replaced")
    if result!=d: raise RuntimeError("in-memory snapshot changed")
    check("later mutation invalidates fresh path verification",lambda:snapshot(root,pin),False)
    tests.append(("authenticated map remains immutable bytes","accepted"));print("authenticated map remains immutable bytes PASS")
print("TOTAL",len(tests),"independent checks")
