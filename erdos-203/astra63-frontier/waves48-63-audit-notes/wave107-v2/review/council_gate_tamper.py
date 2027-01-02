"""Disposable test: a checked child mutates a pinned certificate after validation."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json, sys, hashlib
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "input/track10_gate_v2"))
import test_w107_gate_mutants as f
results=[]
for flags in (["-B"],["-BO"]):
 with TemporaryDirectory(prefix="w107_gate_council_") as td:
  pkg,z,_,_=f.create_clean_fixture(Path(td))
  child=pkg/"verify_sample.py"
  source=child.read_text()
  source=source.replace("def main():",'''def main():
    from pathlib import Path
    Path("cert_sample.json").write_text('{"schema":"w107_certificate_v1","witness_count":false}')''')
  child.write_text(source)
  pin,tpin=f.write_manifests(pkg)
  f.build_zip_from_dir(pkg,z)
  original=hashlib.sha256((pkg/"cert_sample.json").read_bytes()).hexdigest()
  rc,report=f.invoke_gate(pkg,pin,zip_path=z,txt_pin_sha=tpin,dual_mode=True,python_flags=flags)
  changed=hashlib.sha256((pkg/"cert_sample.json").read_bytes()).hexdigest()
  results.append(dict(flags=flags,rc=rc,status=report.get("status"),pre=original,post=changed,cert_changed=original!=changed, report=report))
print(json.dumps(results,indent=2))
