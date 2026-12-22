#!/usr/bin/env python3
"""Negative cases. All mutated files created under tempfile."""
import argparse, copy, importlib.util, json, subprocess,sys,tempfile
from pathlib import Path as P
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest",type=P,required=True);p.add_argument("--root",type=P,required=True);p.add_argument("--verifier",type=P,required=True)
a=p.parse_args()
here=P(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("gate",here/"verify_v20_hardened.py");g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
old=json.loads(a.manifest.read_text())
with tempfile.TemporaryDirectory() as td:
    temp=P(td)
    def deny_manifest(name,m):
        f=temp/"manifest.json";f.write_text(json.dumps(m))
        v=subprocess.run([sys.executable,"-O",str(here/"verify_v20_hardened.py"),"--manifest",str(f),"--root",str(a.root),"--verifier",str(a.verifier)],capture_output=True,text=True)
        if v.returncode==0:raise RuntimeError("gate admitted "+name)
        print("DENIED",name, v.stderr.strip().splitlines()[-1])
    m=copy.deepcopy(old);m["artifacts"]=m["artifacts"][:1];deny_manifest("omitted_artifact",m)
    m=copy.deepcopy(old);m["artifacts"][0]["files"]=[];deny_manifest("unhashed_ledger",m)
    m=copy.deepcopy(old);m["erdos_203_status"]="SOLVED";deny_manifest("status_solved",m)
    m=copy.deepcopy(old);m["artifacts"].append(m["artifacts"][0]);deny_manifest("duplicate_artifact",m)
    m=copy.deepcopy(old);m["artifacts"][0]["files"][0]["rel_path"]="/tmp/escape";deny_manifest("absolute_path",m)
    m=copy.deepcopy(old);m["artifacts"][0]["files"][0]["rel_path"]="../escape";deny_manifest("parent_path",m)
    for is_I,i in [(True,0),(False,1)]:
        original=[g.read_json(x) for x in (a.root/old["artifacts"][i]["expected"]["ledger_file"]).read_text().splitlines()]
        for field,value in [("val_N",10**18),("val_N1",10**18-1),("split_N",[0,0,0]),("horizon_gap",0),("phase",0)]:
            mutated=copy.deepcopy(original);mutated[358][field]=value
            f=temp/"bad.jsonl";f.write_text("\n".join(map(json.dumps,mutated))+"\n")
            try:g.audit_ledger(f,is_I)
            except (ValueError,TypeError,KeyError) as err: print("DENIED",("I" if is_I else "G"),field,str(err))
            else:raise RuntimeError("ledger admitted "+field)
    # Direct test of path parser and resolved symlink protection independent of manifest pin.
    d=temp/"root";d.mkdir();(d/"s").symlink_to(a.manifest.resolve())
    for path in ("/tmp/foo","../foo","s"):
        try:g.path_inside(d.resolve(),path)
        except (ValueError,OSError) as e:print("DENIED path",path,str(e))
        else:raise RuntimeError("path admitted "+path)
print("PASS 19 negative tests")
