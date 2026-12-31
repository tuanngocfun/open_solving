"""Independent gate-council probes; all mutations occur in disposable scratch copies.

Usage: python -B gatecouncil94.py W94_SOURCE WAVE_AUDIT_ROOT REGENERATED_CENSUS
"""
import argparse, hashlib, json, pathlib, shutil, subprocess, sys, tempfile

def run(*args):
    p=subprocess.run([sys.executable, "-B", *map(str,args)],capture_output=True,text=True)
    return p.returncode,p.stdout,p.stderr

def check(name, result, expected):
    rc, out, err=result
    if rc != expected:
        raise RuntimeError((name,rc,expected,out,err))
    try:
        status=json.loads(out)["status"]
    except (ValueError,KeyError):
        status=(out.strip().splitlines() or err.strip().splitlines() or [""])[-1]
    print(name, "rc",rc,"status",status, flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("source","wave_root","census"):
        ap.add_argument(n,type=pathlib.Path)
    a=ap.parse_args()
    src=a.source.resolve()
    root=a.wave_root.resolve()
    census=a.census.resolve()
    fixture=root/"wave92/review"
    master=src/"test_w94_real_cert_regression.py"
    direct=src/"w94_real_cert_verifier.py"
    peer=src/"w94_gate_peer_validator.py"
    bounded=root/"wave93/review/canary_gate.py"
    with tempfile.TemporaryDirectory() as td:
        td=pathlib.Path(td)
        # Work only with the necessary four original files.
        t=td/"fixtures";t.mkdir()
        for n in ("direction.json","fold.tsv","batch.tsv","join.json"):
            shutil.copy2(fixture/n,t/n)
        check("genuine_master",run(master,"--verify-live-bundle",t),0)
        (t/"join.json").write_text('{"status":"FAIL","ids":[],"count":0}\n')
        check("invalid_join_unmodified_master",run(master,"--verify-live-bundle",t),0)
        check("missing_real_dir_peer_selftest",run(peer,"--selftest","--real-dir",td/"absent"),0)
        (t/"batch.tsv").unlink()
        check("missing_batch_unmodified_direct",run(direct,"--verify-batch1a",t),0)
        check("missing_batch_unmodified_master",run(master,"--verify-live-bundle",t),1)
        # Duplicate row after the genuine rows: every row value remains the same,
        # manifest self-hash updated, but a canonical eight-row table is lost.
        data=(t/"fold.tsv").read_bytes()
        extra=data.splitlines()[0]+b"\n"
        (t/"fold.tsv").write_bytes(data+extra);(t/"batch.tsv").write_bytes(data+extra)
        j=json.loads((t/"direction.json").read_text())
        j["gcd_sha256"]=hashlib.sha256(data+extra).hexdigest()
        (t/"direction.json").write_text(json.dumps(j,sort_keys=True))
        check("duplicate_gcd_row_rehashed_direct",run(direct,"--verify-batch1a",t),0)
        check("duplicate_gcd_row_rehashed_master",run(master,"--verify-live-bundle",t),1)
        # W93 bounded canary accepts its unchanged pin and correct census.
        check("W93_genuine_bounded",run(bounded,root,census,"--self-test"),0)
        # Only copy the files needed by the prior canary; altered join is not
        # in the bounded scope. Duplicate TSV and wrong census independently fail.
        local=td/"audit_root"/"wave92/review";local.mkdir(parents=True)
        for n in ("direction.json","fold.tsv","batch.tsv","peer.py","SHA256SUMS.txt","join.json"):
            shutil.copy2(fixture/n,local/n)
        (local/"join.json").write_text('{"status":"FAIL","ids":[]}\n')
        check("W93_bad_join_outside_scope",run(bounded,td/"audit_root",census),0)
        (local/"fold.tsv").write_bytes(data+extra);(local/"batch.tsv").write_bytes(data+extra)
        check("W93_duplicate_rehashed_table",run(bounded,td/"audit_root",census),1)
        (local/"fold.tsv").write_bytes(data);(local/"batch.tsv").write_bytes(data)
        badc=td/"census.tsv";badc.write_bytes(census.read_bytes()+b"\n")
        check("W93_wrong_census",run(bounded,td/"audit_root",badc),1)
        # Mock child boundary: tamper code in isolated copy, not evidence.
        package=td/"mock_source";shutil.copytree(src,package)
        (package/"w94_real_cert_verifier.py").write_text('print(\'{"status":"PASS","all_passed":false,"errors":["no arithmetic"],"periods_verified":0}\')\n')
        bogus=td/"bogus";bogus.mkdir()
        for n in ("direction.json","fold.tsv","batch.tsv","join.json"):
            (bogus/n).write_text("not a certificate\n")
        check("mock_child_no_arithmetic",run(package/master.name,"--verify-live-bundle",bogus),0)
if __name__=="__main__":
    main()
