from pathlib import Path
import json, tempfile, shutil, subprocess, sys
from pinned_integrity import archive, verify_members, verify_unchanged,sha,J,T
src=Path(sys.argv[1]); zipfile=Path(sys.argv[2])
snap=archive(zipfile)
verify_unchanged(src,snap)

def reject(fn):
    try: fn()
    except ValueError as e: return str(e)
    raise RuntimeError("unexpected accept")

with tempfile.TemporaryDirectory() as td:
    root=Path(td)/"inputs"
    shutil.copytree(src,root)
    target=root/"CLAIMS.json"
    subprocess.run([sys.executable,"-c","import pathlib,sys;pathlib.Path(sys.argv[1]).write_text('{}')",str(target)],check=True)
    post_mutation=reject(lambda:verify_unchanged(root,snap))
    shutil.rmtree(root)
    shutil.copytree(src,root)
    (root/"unexpected.txt").write_text("extra")
    extra_file=reject(lambda:verify_unchanged(root,snap))
members={p.relative_to(src).as_posix():p.read_bytes() for p in src.rglob("*") if p.is_file()}
del members["track9_lean4/W107Extensions.lean"]
j={n:sha(b) for n,b in members.items() if n not in {J,T}}
members[J]=json.dumps(j).encode()
members[T]="".join(f"{d}  {n}\n" for n,d in j.items()).encode()
repinned_missing_lean=reject(lambda:verify_members(members,("",sha(members[J]),sha(members[T]))))
print(json.dumps({"stock":"INTEGRITY_ONLY_PASS","post_child_mutation":post_mutation,"extra_output":extra_file,"repinned_missing_lean":repinned_missing_lean},sort_keys=True))
