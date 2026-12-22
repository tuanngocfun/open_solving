#!/usr/bin/env python3
"""Build the original verifier's staging tree from SHA-pinned retained files.
No repeated copies are tracked in Git. This is not a proof/score generator.
"""
from pathlib import Path,PurePosixPath
from hashlib import sha256
import json,sys,shutil
ROOT=Path(__file__).resolve().parents[3]
MANIFEST=ROOT/'w21audit/w20/W20A-09_release_verifier/release_manifest_v20.json'
MANIFEST_SHA='273efe209a2bcde48f053f51fa1c85003fd67499e85e73eeba7e480ef5416024'
def require(c,m):
    if not c: raise RuntimeError(m)
def digest(p): return sha256(p.read_bytes()).hexdigest()
def main():
    require(len(sys.argv)==2,'usage: prepare_staging.py EMPTY_OUTPUT_DIR')
    dest=Path(sys.argv[1]).resolve()
    require(dest.is_dir() and not any(dest.iterdir()),'target directory must exist and be empty')
    require(digest(MANIFEST)==MANIFEST_SHA,'manifest SHA mismatch')
    wanted={}
    for artifact in json.loads(MANIFEST.read_text())['artifacts']:
        for rec in artifact['files']:
            rel=PurePosixPath(rec['rel_path'])
            require(not rel.is_absolute() and '..' not in rel.parts and rel.as_posix()==rec['rel_path'],'bad path')
            require(rec['rel_path'] not in wanted,'duplicate file path')
            wanted[rec['rel_path']]=rec['sha256']
    available={}
    for wave in (ROOT/'w21audit/w18',ROOT/'w21audit/w19',ROOT/'w17audit/w16',ROOT/'w17audit/w17'):
        for p in sorted(wave.rglob('*')):
            if p.is_file() and not p.is_symlink(): available[digest(p)]=p
    require(len(wanted)==32,'expected 32 paths')
    for rel,h in wanted.items():
        require(h in available,f'missing pinned file: {rel}')
        p=dest/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(available[h],p)
        require(digest(p)==h,'copy checksum mismatch')
    print('PASS: staged 32 SHA-pinned files without duplicate tracking')
if __name__=='__main__':main()
