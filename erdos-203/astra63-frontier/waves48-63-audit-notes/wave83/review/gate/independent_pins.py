#!/usr/bin/env python3
"""Verify every literal source pin against both Git objects and worktree bytes."""
import argparse, ast, hashlib, json, pathlib, subprocess
parser=argparse.ArgumentParser()
parser.add_argument('--repo',required=True,type=pathlib.Path)
parser.add_argument('--source',required=True,type=pathlib.Path)
parser.add_argument('--out',type=pathlib.Path)
a=parser.parse_args()
tree=ast.parse((a.source/'external_preflight_w83.py').read_text())
values={n.targets[0].id:n.value for n in tree.body if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name)}
head=ast.literal_eval(values['EXPECTED_HEAD'])
node=values['TRANSITIVE_PINS']
if not isinstance(node,ast.Dict): raise ValueError('expected literal pins')
items=[(ast.literal_eval(k),ast.literal_eval(v)) for k,v in zip(node.keys,node.values)]
if len(items)!=664 or len(dict(items))!=664: raise ValueError('pin uniqueness/count')
actual=subprocess.check_output(['git','-C',str(a.repo),'rev-parse','HEAD'],text=True).strip()
if actual!=head: raise ValueError('head')
root='erdos-203/astra63-frontier/waves48-63-audit-notes'
for p,h in items:
    rel=pathlib.PurePosixPath(p)
    if rel.is_absolute() or '..' in rel.parts: raise ValueError('nonportable pin')
    f=a.repo/root/p
    work=f.read_bytes()
    blob=subprocess.check_output(['git','-C',str(a.repo),'cat-file','blob',head+':'+root+'/'+p])
    if work!=blob or hashlib.sha256(blob).hexdigest()!=h: raise ValueError('pin mismatch: '+p)
counts={}
for p,h in items: counts[p.split('/')[0]]=counts.get(p.split('/')[0],0)+1
result={'status':'PASS','base':head,'unique_pins':len(items),'worktree_exact':len(items),'git_blobs_exact':len(items),'wave_counts':counts}
s=json.dumps(result,indent=2,sort_keys=True)+'\n'
if a.out:a.out.write_text(s)
else:print(s)
