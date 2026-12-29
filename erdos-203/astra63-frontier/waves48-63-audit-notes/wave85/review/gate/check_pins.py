"""Check independently parsed pin map against bytes in the pinned commit and checkout."""
import argparse, ast, hashlib, json, pathlib, subprocess
p=argparse.ArgumentParser()
p.add_argument('--source',required=True)
p.add_argument('--repo',required=True)
p.add_argument('--out',required=True)
a=p.parse_args()
s=pathlib.Path(a.source)
repo=pathlib.Path(a.repo)
root='erdos-203/astra63-frontier/waves48-63-audit-notes'
head=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
tree=ast.parse((s/'external_preflight_w85.py').read_text())
embedded=next(ast.literal_eval(x.value) for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='TRANSITIVE_PINS' for t in x.targets))
cache=json.loads((s/'w85_pins_cache.json').read_text())
cache=cache.get('pins',cache)
def sha(b): return hashlib.sha256(b).hexdigest()
paths=set(subprocess.check_output(['git','-C',str(repo),'ls-tree','-r','--name-only',head],text=True).splitlines())
bad=[]
for rel,expected in embedded.items():
    path=root+'/'+rel
    if path not in paths:
        bad.append({'path':path,'problem':'not tracked'})
        continue
    blob=subprocess.check_output(['git','-C',str(repo),'show',head+':'+path])
    if sha(blob)!=expected or sha((repo/path).read_bytes())!=expected:
        bad.append({'path':path,'problem':'digest mismatch'})
out={'head':head,'embedded_pins':len(embedded),'cache_pins':len(cache),'maps_equal':embedded==cache,'tracked_pins_verified':len(embedded)-len(bad),'bad':bad}
out['status']='PASS' if head=='3c8d5de9b4fe4302ebfb6fded8e3049ca567d705' and len(embedded)==871 and embedded==cache and not bad else 'FAIL'
pathlib.Path(a.out).write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
raise SystemExit(0 if out['status']=='PASS' else 1)
