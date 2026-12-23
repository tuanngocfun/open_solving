"""Independent exact CLI and path lease scope tests; Python -B -O."""
import hashlib,json,os,subprocess,sys,tempfile
from pathlib import Path
from unittest.mock import patch
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parent))
import pinned_gate_v4 as g
def sha(x):return hashlib.sha256(x).hexdigest()
def need(c,msg):
    if not c:raise RuntimeError(msg)
def fixture(root,policy):
    root.mkdir()
    row=dict(q=11,kernel_type="row_support_B0B1",prior_cap_model="model_b_restored",moment_weight_type="w_p",family_label="w_p",dmax_declared=5000,dmax_used=5000,old_S="100",new_S="80",delta_S="-20",status="PASS")
    doc=dict(schema_version=2,scale_S=str(10**24),moment_weight_type="w_p",family_label="w_p",rows=[row],summary=dict(sum_delta_S="-20",pass_only_sum_delta_S="-20",pass_count=1,row_count=1))
    payload=json.dumps(doc).encode()
    (root/"result.json").write_bytes(payload)
    manifest=(sha(payload)+"  result.json\n").encode()
    (root/"SHA256SUMS.txt").write_bytes(manifest)
    raw=json.dumps(dict(manifest_sha256=sha(manifest),inventory=["result.json"],results=[dict(path="result.json",moment_weight_type="w_p",family_label="w_p",dmax=5000,rows=[row])])).encode()
    policy.write_bytes(raw)
    return sha(raw),sha(manifest),payload

def cli(root,p,pin):
    return subprocess.run([sys.executable,"-B","-O",str(HERE.parent/"pinned_gate_v4.py"),"results",str(root),str(p),pin],text=True,capture_output=True)
with tempfile.TemporaryDirectory() as td:
    t=Path(td)
    root=t/"bundle"; p=t/"policy.json"
    pin,mpin,payload=fixture(root,p)
    r=cli(root,p,pin)
    need(r.returncode==0 and r.stdout.startswith("PINNED_RESULT_ARITHMETIC_ONLY: PASS "),"real positive CLI failed")
    summary=json.loads(r.stdout.partition("PASS ")[2])
    need(summary=={"w_p":{"q_count":1,"pass_only_sum_delta_S":-20}},"unexpected summary")
    print("PASS real results CLI exact summary")
    r=cli(root,p,"0"*64)
    need(r.returncode==1 and "external policy pin mismatch" in r.stderr,"wrong policy pin not semantically rejected")
    print("PASS real results CLI wrong outside pin")
    link=t/"policy_link.json";link.symlink_to(p)
    r=cli(root,link,pin)
    need(r.returncode==1 and "REJECT" in r.stderr,"policy leaf symlink accepted")
    print("PASS real CLI rejects leaf policy symlink")
    r=cli(root,p,pin.upper())
    need(r.returncode==1 and "external policy pin mismatch" in r.stderr,"uppercase pin accepted")
    print("PASS real results CLI noncanonical uppercase policy pin")
    # File/directory ancestor conflict cannot be represented by a valid snapshot.
    conflict=t/"conflict";conflict.mkdir(); (conflict/"x").mkdir(); (conflict/"x/y").write_bytes(b"Y")
    bad_manifest=(sha(b"X")+"  x\n"+sha(b"Y")+"  x/y\n").encode()
    (conflict/"SHA256SUMS.txt").write_bytes(bad_manifest)
    try:g.snapshot(conflict,sha(bad_manifest))
    except (g.Reject,OSError):pass
    else:raise RuntimeError("file/dir conflict accepted")
    print("PASS manifest file/dir conflict rejected")
    # Stale path after opening root: authentic bytes can still be read via fd.
    old=g.snapshot_fd
    switched=False
    saved=t/"saved"
    def rename_root_then_read(fd,expected):
        global switched
        root.rename(saved)
        root.mkdir()
        (root/"result.json").write_bytes(b"changed_path_not_authenticated")
        switched=True
        return old(fd,expected)
    with patch.object(g,"snapshot_fd",rename_root_then_read):
        snapshot=g.snapshot(root,mpin)
    need(switched and snapshot=={"result.json":payload},"unexpected FD snapshot")
    need((root/"result.json").read_bytes()!=snapshot["result.json"],"fixture failed")
    print("PASS descriptor bytes remain pinned despite root rename; path not a lease")
    try:g.snapshot(root,mpin)
    except (g.Reject,OSError):pass
    else:raise RuntimeError("changed root accepted on fresh verify")
    print("PASS changed root rejected on fresh verify")
print("7/7 new checks pass")
