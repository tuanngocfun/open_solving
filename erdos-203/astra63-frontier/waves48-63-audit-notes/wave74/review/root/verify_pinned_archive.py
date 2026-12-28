"""Independent byte-binding of the original Wave74 archive before package execution."""
import argparse, hashlib, stat, zipfile
from pathlib import Path, PurePosixPath

SHA="a50edfa2068efe4c0a84245edc116e9b5503288a235512b19d3df42e275a4eb8"
def verify(zpath, pkg):
    if hashlib.sha256(zpath.read_bytes()).hexdigest()!=SHA:
        raise ValueError("Wrong archive digest")
    with zipfile.ZipFile(zpath) as z:
        infos=z.infolist()
        names=[x.filename for x in infos]
        if len(names)!=10 or len(set(names))!=10 or z.testzip() is not None:
            raise ValueError("Archive count/uniqueness/integrity")
        for i in infos:
            p=PurePosixPath(i.filename)
            if p.is_absolute() or '..' in p.parts or '\\' in i.filename or i.is_dir() or (i.external_attr>>16 & 0o170000) not in (0,stat.S_IFREG):
                raise ValueError("Nonregular or unsafe archive entry")
        actual=set()
        for p in pkg.rglob('*'):
            mode=p.lstat().st_mode
            if stat.S_ISDIR(mode): continue
            if not stat.S_ISREG(mode): raise ValueError("Nonregular extracted entry")
            actual.add(p.relative_to(pkg).as_posix())
        if actual!=set(names):
            raise ValueError("Extracted set differs")
        for n in names:
            if (pkg/n).read_bytes()!=z.read(n): raise ValueError("Extracted bytes differ: "+n)
        manifest=z.read('SHA256SUMS.txt').decode('utf-8').splitlines()
        found={}
        for l in manifest:
            d,n=l.split('  ',1)
            if n in found:raise ValueError("Duplicate manifest entry")
            found[n]=d
        if set(found)!=actual-{'SHA256SUMS.txt'}:raise ValueError("Manifest coverage")
        if not all(hashlib.sha256(z.read(n)).hexdigest()==d for n,d in found.items()):raise ValueError("Manifest mismatch")
    return len(names), len(found)

def main():
    a=argparse.ArgumentParser();a.add_argument('zip',type=Path);a.add_argument('package',type=Path);n=a.parse_args()
    print('PASS exact trusted input archive and manifest:',verify(n.zip,n.package))
if __name__=='__main__':main()
