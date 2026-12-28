#!/usr/bin/env python3
"""Byte-check the specific authentic Wave75 input without invoking archive code."""
import hashlib,stat,sys,zipfile
from pathlib import Path,PurePosixPath
SHA='fd5e4a089e78ab2304e68411241342991e932b272feccc4c1c1ef488ec1b4290'
def need(ok,msg):
    if not ok: raise ValueError(msg)
p=Path(sys.argv[1]); d=Path(sys.argv[2]); need(hashlib.sha256(p.read_bytes()).hexdigest()==SHA,'archive SHA')
with zipfile.ZipFile(p) as z:
    need(z.testzip() is None,'CRC')
    entries={}
    for i in z.infolist():
        n=i.filename; q=PurePosixPath(n)
        need(n==q.as_posix() and not q.is_absolute() and '..' not in q.parts and '\\' not in n and not i.is_dir() and n not in entries,'path/duplicate')
        need((i.external_attr>>16)&0o170000 in (0,stat.S_IFREG),'mode')
        entries[n]=z.read(i)
    manifest={}
    for line in entries['SHA256SUMS.txt'].decode('utf-8').splitlines():
        h,n=line.split('  ',1); need(n not in manifest and len(h)==64,'manifest')
        manifest[n]=h
    need(set(manifest)==set(entries)-{'SHA256SUMS.txt'},'manifest coverage')
    for n,h in manifest.items(): need(hashlib.sha256(entries[n]).hexdigest()==h,'member hash '+n)
    actual={x.relative_to(d).as_posix():x.read_bytes() for x in d.rglob('*') if x.is_file()}
    need(actual==entries,'extracted bytes')
    need(len(entries)==15,'entry count')
    print('PASS authentic ZIP hash, CRC, 15 entries, 14/14 payload hashes, exact extracted-tree bytes')
