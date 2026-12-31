"""Replay public W94 CLI flaws without preserving any modified input outside temporary directories."""
import argparse, hashlib, json, pathlib, shutil, subprocess, sys, tempfile

def run(script, flag, dest):
    result = subprocess.run([sys.executable, "-B", str(script), flag, str(dest)], capture_output=True, text=True)
    return result.returncode, json.loads(result.stdout)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=pathlib.Path)
    parser.add_argument("fixtures", type=pathlib.Path)
    args = parser.parse_args()
    m = args.source / "test_w94_real_cert_regression.py"
    v = args.source / "w94_real_cert_verifier.py"
    original = args.fixtures
    with tempfile.TemporaryDirectory() as tmp:
        fj = pathlib.Path(tmp) / "join"
        shutil.copytree(original, fj)
        (fj / "join.json").write_text('{"status":"FAIL","public_total":0,"certified":557}\n')
        rc, payload = run(m, "--verify-live-bundle", fj)
        result = {"tampered_join": {"returncode": rc, "status": payload["status"], "checks":payload["checks"]}}
        fg = pathlib.Path(tmp) / "gcd"
        shutil.copytree(original, fg)
        doc = json.loads((fg / "direction.json").read_bytes())
        row = doc["rows"][1]
        if row["L"] != 10920000:
            raise ValueError("unexpected source row")
        row.update(gcd_hex="0x7", residual_hex="0x1",known=[[7,6,1]],bins=[],global_known_mass="1/6",directional_known="0",tail="0",bound="0",margin="1",passed=True)
        lines=(fg / "fold.tsv").read_text().splitlines()
        f="\n".join("10920000\t7" if s.startswith("10920000\t") else s for s in lines)+"\n"
        for name in ("fold.tsv", "batch.tsv"):
            (fg / name).write_text(f)
        doc["gcd_sha256"]=hashlib.sha256(f.encode()).hexdigest()
        (fg / "direction.json").write_text(json.dumps(doc,sort_keys=True))
        rc, payload = run(v, "--verify-batch1a", fg)
        result["forged_gcd_direct"]={"returncode":rc, "status":payload["status"],"known":payload["total_known_incidences"],"mutations_rejected":payload["updated_hash_mutations_rejected"]}
        rc,payload = run(m, "--verify-live-bundle", fg)
        result["forged_gcd_master"]={"returncode":rc,"status":payload["status"]}
        print(json.dumps(result,indent=2))
        # Regression expectation describes *incoming* vulnerability; not a proof certificate.
        if (result["tampered_join"]["status"],result["forged_gcd_direct"]["status"],result["forged_gcd_master"]["status"]) != ("PASS", "PASS","FAIL"):
            raise RuntimeError("Behavior changed; inspect separately")
if __name__ == "__main__":
    main()
