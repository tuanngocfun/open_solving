#!/usr/bin/env python3
"""Independent archive-integrity gate only; not a live mathematical release gate."""
import hashlib,re,sys,tempfile,shutil
from pathlib import Path,PurePosixPath

def require(ok,msg):
    if not ok: raise ValueError(msg)

def check(root,expected=22):
    root=Path(root)
    mf=root/'SHA256SUMS.txt'
    require(mf.is_file() and not mf.is_symlink(),'missing or symlinked manifest')
    paths={}
    for line in mf.read_text().splitlines():
        match=re.fullmatch(r'([0-9a-f]{64})  (.+)',line)
        require(match is not None,'invalid manifest row')
        sha,name=match.groups();p=PurePosixPath(name)
        require(not p.is_absolute() and '..' not in p.parts and str(p)==name and '\\' not in name and name!='SHA256SUMS.txt','noncanonical path')
        require(name not in paths,'duplicate manifest path');paths[name]=sha
    physical={}
    for f in root.rglob('*'):
        require(not f.is_symlink(),'symlink')
        if f.is_file() and f!=mf:physical[f.relative_to(root).as_posix()]=f
    require(len(paths)==expected and set(paths)==set(physical),'manifest count or membership mismatch')
    for name,sha in paths.items():require(hashlib.sha256(physical[name].read_bytes()).hexdigest()==sha,'hash mismatch '+name)
    return len(paths)

def mutate_test(root):
    with tempfile.TemporaryDirectory() as td:
        copy=Path(td)/'test';shutil.copytree(root,copy);mf=copy/'SHA256SUMS.txt';original=mf.read_text();one=original.splitlines()[0]
        for name,loc,payload in [('duplicate',mf,(one+'\n')*22),('missing',mf,None),('omission',mf,'\n'.join(original.splitlines()[1:])+'\n'),('extra_file',copy/'unlisted.txt','x')]:
            mf.write_text(original)
            if payload is None:loc.unlink()
            else:loc.write_text(payload)
            try:check(copy)
            except ValueError as err:print('REJECT',name,str(err))
            else:raise RuntimeError('false acceptance '+name)
            if loc!=mf:loc.unlink()
        print('MUTATIONS 4/4 rejected')
if __name__=='__main__':
    p=Path(sys.argv[1]);print('STATIC_ARCHIVE_INTEGRITY',check(p),'unique exact checksums');mutate_test(p);print('NOT_A_MATHEMATICAL_RELEASE_GATE')
