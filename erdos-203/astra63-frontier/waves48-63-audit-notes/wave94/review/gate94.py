"""Independent W94 adversarial replay probes. Usage: python -B gate94.py SOURCE_DIR W92_REVIEW_DIR."""
import copy
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile

source = Path(sys.argv[1]).resolve()
certs = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(source))
import w94_gate_peer_validator as gate
import w94_real_cert_verifier as rcv

def dump(path, value):
    path.write_text(json.dumps(value, sort_keys=True) + "\n", encoding="utf-8")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rehash_root(m, base):
    cert_digests = {k: sha(base / m["real_certificates"][k+"_path"])
                    for k in ("direction","fold","batch","join")}
    track_digests = []
    for tid, entry in m["tracks"].items():
        p = base / entry["artifact_path"]
        entry["artifact_sha256"] = sha(p)
        entry["binding_id"] = gate.compute_track_binding(m["pinned_commit_sha"],tid,entry["artifact_path"],entry["artifact_sha256"])
        track_digests.append(f'{tid}:{entry["artifact_sha256"]}')
    m["root_digest"] = gate.compute_canonical_root_digest(m,track_digests,cert_digests)

def run_gate(tag, alter):
    with tempfile.TemporaryDirectory() as t:
        b = Path(t)
        m = gate.build_real_cert_manifest(str(b),str(certs))
        alter(m,b)
        rehash_root(m,b)
        status,result=gate.validate_gate_peer_manifest(m,str(b))
        print(tag,status,result)
        if status!=0: raise RuntimeError((tag,result))

def fake_tracks(m,b):
    for tid,entry in m["tracks"].items():
        path = b / entry["artifact_path"]
        x=json.loads(path.read_text())
        x["case_count"]=1
        dump(path,x)

def fake_t08(m,b):
    m["t08_rows"]=[{"period_L":1,"origin":"live","pooled":False,"fixture_only":"true"},
                   {"period_L":1,"origin":"fixture","pooled":False}]

def fake_join(m,b):
    p=b/m["real_certificates"]["join_path"]
    j=json.loads(p.read_text())
    j["counts"]={"canonical":1,"finite_union":557,"remaining":0}
    j["ids"]["canonical"]=[1]
    j["ids"]["canary"]=[]
    j["ids"]["inherited"]=[]
    j["ids"]["remaining"]=[]
    j["batches"]={}
    dump(p,j)
    m["t09_cohort"].update({"total":1,"certified":557,"remaining":0})

run_gate("FAKE_TRACKS_NO_ARITHMETIC", fake_tracks)
run_gate("T08_NONCOHORT_AND_CROSS_ORIGIN_DUPLICATE", fake_t08)
run_gate("FORGED_JOIN_COUNTS_AND_SETS", fake_join)

# Mutate a genuine residual bin to a larger, false order; arithmetic
# product/capacity still fits; recompute report fractions and SHA.
with tempfile.TemporaryDirectory() as t:
    b=Path(t)
    for name in ("fold.tsv", "batch.tsv"):
        (b/name).write_bytes((certs/name).read_bytes())
    j=json.loads((certs/"direction.json").read_text())
    r=j["rows"][0]
    bin_=r["bins"][0]
    old_d=bin_["d"]
    p=int(bin_["bin_hex"],16)
    d=r["L"]
    q,k=r["q"],r["k"]
    step=math.lcm(d,2)
    first=1+((rcv.PRIME_CUTOFF-1)//step+1)*step
    bin_.update(d=d,step=step,first=first)
    old_tail=Fraction(r["tail"])
    new_tail=Fraction(1,d)*Fraction(q,q-k)
    bound=Fraction(r["directional_known"])+new_tail
    r.update(tail=str(new_tail), bound=str(bound), margin=str(1-bound))
    pth=b/"direction.json"
    dump(pth,j)
    status=rcv.replay_batch1a_certificates(str(pth),str(b/"fold.tsv"),str(b/"batch.tsv"),sha(pth))
    print("BIN_RELABEL_ACCEPTED",{"L":r["L"],"prime":p,"old_order":old_d,"forged_order":d,"congruence":p%d,"old_tail":str(old_tail),"forged_tail":str(new_tail),"replay":status["status"]})
    out=subprocess.run([sys.executable,"-B",str(source/"w94_real_cert_verifier.py"),"--verify-batch1a",str(b)],capture_output=True,text=True)
    print("UNPINNED_CLI_ACCEPTS_FALSE_BIN",out.returncode,out.stdout.strip(),out.stderr.strip())
    if out.returncode!=0: raise RuntimeError(out.stderr)

with tempfile.TemporaryDirectory() as t:
    out=subprocess.run([sys.executable,"-B",str(source/"w94_gate_peer_validator.py"),"--selftest","--real-dir",t],capture_output=True,text=True)
    print("MISSING_REAL_DIR_SELFTEST",out.returncode,out.stdout.strip())

with tempfile.TemporaryDirectory() as t:
    b=Path(t)
    for name in ("direction.json","fold.tsv","batch.tsv"):
        (b/name).write_bytes((certs/name).read_bytes())
    dump(b/"join.json",{"status":"FAIL","canonical":[1],"count":0})
    out=subprocess.run([sys.executable,"-B",str(source/"test_w94_real_cert_regression.py"),"--verify-live-bundle",str(b)],capture_output=True,text=True)
    print("MASTER_LIVE_ACCEPTS_FALSE_JOIN",out.returncode,json.loads(out.stdout)["status"] if out.stdout else out.stderr)
    if out.returncode!=0: raise RuntimeError(out.stdout+out.stderr)

# For APIs that treat arbitrary expected_gcd input as mathematical truth,
# a proper factorization of an intentionally incomplete GCD passes.
with tempfile.TemporaryDirectory() as t:
    b=Path(t)
    j=json.loads((certs/"direction.json").read_text())
    rows=j["rows"]
    # retain selected factors only for the second genuine period; preserve
    # row 0 and remaining exact canaries so supplied mutation tests run.
    r=rows[1]
    keep=[x for x in r["known"] if x[0] in r["selected_primes"]]
    tiny=math.prod(p**v for p,e,v in keep)
    r.update(gcd_hex=hex(tiny),known=keep,residual_hex="0x1",bins=[],
             global_known_mass=str(sum((Fraction(1,e) for p,e,v in keep),Fraction(0))),
             directional_known="0",tail="0",bound="0",margin="1")
    lines=(certs/"fold.tsv").read_text().splitlines()
    changed=[f'{r["L"]}\t{tiny:x}' if int(line.split("\t")[0])==r["L"] else line for line in lines]
    for name in ("fold.tsv","batch.tsv"):
        (b/name).write_text("\n".join(changed)+"\n")
    j["gcd_sha256"]=sha(b/"fold.tsv")
    dump(b/"direction.json",j)
    out=subprocess.run([sys.executable,"-B",str(source/"w94_real_cert_verifier.py"),"--verify-batch1a",str(b)],capture_output=True,text=True)
    result=json.loads(out.stdout)
    print("UNPINNED_CLI_ACCEPTS_TRUNCATED_GCD",out.returncode,{"L":r["L"],"false_gcd":tiny,"status":result["status"],"incidences":result["total_known_incidences"],"mutations":result["updated_hash_mutations_rejected"]})
    if out.returncode!=0: raise RuntimeError(out.stdout+out.stderr)
