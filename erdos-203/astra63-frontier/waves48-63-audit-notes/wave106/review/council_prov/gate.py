"""Pinned package integrity gate and explicitly scoped seven-child smoke runner.
Place outside extracted candidate; expected manifest digests pinned from verified input.
Not an arithmetic certificate or production verifier.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

JSON_PIN='73ec9f3d40d210bbf81f30c8d01feaf9b7c049412fb2ae4e7a0780b600feca3d'
TXT_PIN='9e6a8a8980cd9dbffd4758e63de7ebeea2c7edd2ee3ef0dfd5ef7c9539d3f3ea'
SCRIPTS=[
 'track1_mod36_pivot/w106_transverse_pivot_and_anchors.py',
 'track2_h3_balanced/w106_h3_balanced_resultant.py',
 'track4_h3_moments/w106_h3_symbolic_det_check.py',
 'track5_h3_reciprocal_bridge/w106_h3_reciprocal_countermodel.py',
 'track6_multi_pivot/w106_multi_pivot_23_239.py',
 'track7_census35000/w106_census_density_audit.py',
 'track9_redteam/w106_order_gate_int_guard_test.py',
]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def validate(root):
    paths=list(root.rglob('*'))
    if any(p.is_symlink() for p in paths):
        raise ValueError('SYMLINK')
    manifests=[root/'MANIFEST_SHA256.json', root/'MANIFEST_SHA256.txt']
    if not all(p.is_file() for p in manifests):
        raise ValueError('MANIFEST_MISSING')
    if [sha(p) for p in manifests]!=[JSON_PIN, TXT_PIN]:
        raise ValueError('MANIFEST_PIN')
    expected=json.loads(manifests[0].read_text())
    text=dict((line[66:],line[:64]) for line in manifests[1].read_text().splitlines())
    if len(expected)!=24 or expected!=text:
        raise ValueError('MANIFEST_FORMAT')
    actual={p.relative_to(root).as_posix():sha(p) for p in paths if p.is_file() and p not in manifests}
    if actual!=expected:
        raise ValueError('FILE_HASH_OR_SET')
    return len(actual)
def child_args(script,level):
    if level not in (0,1,2): raise ValueError('BAD_OPTIMIZE')
    return [sys.executable,'-B'+'O'*level,str(script)]
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path)
    ap.add_argument('--smoke',action='store_true')
    args=ap.parse_args()
    n=validate(args.root)
    result={'status':'PINNED_BYTES_PASS','verified':n}
    if args.smoke:
        children={}
        for rel in SCRIPTS:
            raw=subprocess.check_output(child_args(args.root/rel,sys.flags.optimize),text=True,cwd=args.root)
            parsed=json.loads(raw)
            if not isinstance(parsed,dict) or not parsed: raise ValueError('EMPTY_CHILD_OUTPUT')
            children[rel]=parsed
        result.update(status='PINNED_SEVEN_CHILD_SMOKE_PASS',results=children)
    print(json.dumps(result,sort_keys=True))
if __name__=='__main__': main()
