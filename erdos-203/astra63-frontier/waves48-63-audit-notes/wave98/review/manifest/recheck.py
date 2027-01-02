"""Independent evidence inventory and W92 archived-byte replay (not a general proof gate)."""
import ast, hashlib, json, pathlib, sys
incoming=pathlib.Path(sys.argv[1])
repo=pathlib.Path(sys.argv[2])
w=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
source=(incoming/'w98_redteam_and_manifest.py').read_text()
tree=ast.parse(source)
def const(name):
    return next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name) and n.target.id==name)
pins=const('PINNED_W92_FIXTURE_SHA256')
gov=const('GOVERNANCE_LOCKS')
files=[]
for name,expected in pins.items():
    data=(w/'wave92/review'/name).read_bytes()
    got=hashlib.sha256(data).hexdigest()
    files.append(dict(name=name,bytes=len(data),expected=expected,actual=got,match=got==expected))
gate=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='verify_manifest_v2')
gate_names=sorted({n.id for n in ast.walk(gate) if isinstance(n,ast.Name)})
out={'scope':'archived byte pins and source contract only','all_w92_file_hashes_match':all(f['match'] for f in files),'fixture_hashes':files,'incoming_files':sorted(p.name for p in incoming.iterdir() if p.is_file()),'governance_locks_declared':gov,'gate_references_w92_pins':'PINNED_W92_FIXTURE_SHA256' in gate_names,'gate_references_path_or_file_reader':bool({'Path','open','read_bytes'}&set(gate_names))}
print(json.dumps(out,indent=2,sort_keys=True))
