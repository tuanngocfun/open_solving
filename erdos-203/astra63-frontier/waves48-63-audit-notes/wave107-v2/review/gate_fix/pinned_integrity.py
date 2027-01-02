"""Independent integrity/immutability helper, not a mathematical gate."""
import hashlib
import json
import pathlib
import re
import stat
import tempfile
import zipfile

PINS = ("4df7631ca7aa0845f7337e7768ff70f4ad539d6b1c0ccc7d6f0cadf27e2f1d98",
        "1f36c5a8a1861cf5d2b8acb9b9cc1a0cd8232d7c08db0da057c2fb61622afc9c",
        "dedd571ffb32299d5269520cb4d744311951e857b2936a12f4762745e59e16b4")
REQUIRED = {
    "CLAIMS.json", "WAVE107_VERDICT.md", "WAVE107_EXECUTION_PLAYBOOK.md",
    "track1_h3_all48/all48.json", "track1_h3_all48/classifier.cpp",
    "track3_h3_char0/track3_h3_char0.py",
    "track4_h3_unbalanced/track4_census.py",
    "track5_h3_hall_interior/w107_interior_sweep.cpp",
    "track6_mod36_cap60000/verify_mod36_cap60000.py",
    "track6_mod36_cap60000/opt_cap60000_freshlp_mod36.json",
    "track7_cardinality1506/verify_mod36_cardinality1506.py",
    "track8_census_100k/track8_census.cpp",
    "track8_census_100k/track8_census_100k.tsv",
    "track9_lean4/W107Extensions.lean",
    "track10_gate_v2/run_w107_failclosed_gate.py",
    "track10_gate_v2/test_w107_gate_mutants.py"
}
J="MANIFEST_SHA256.json"
T="MANIFEST_SHA256.txt"

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def unique_pairs(pairs):
    d={}
    for k,v in pairs:
        require(k not in d,"duplicate JSON key")
        d[k]=v
    return d

def verify_members(members, pins, required=REQUIRED):
    require(J in members and T in members,"missing manifests")
    require(sha(members[J])==pins[1] and sha(members[T])==pins[2],"manifest pin mismatch")
    j=json.loads(members[J], object_pairs_hook=unique_pairs)
    require(type(j) is dict and j,"manifest shape")
    t={}
    for line in members[T].decode("utf-8").splitlines():
        m=re.fullmatch(r"([a-f0-9]{64})  (.+)",line)
        require(m is not None,"bad text manifest")
        digest,name=m.groups()
        require(name not in t,"duplicate text key")
        t[name]=digest
    require(j==t,"manifest disagreement")
    require(set(j)==set(members)-{J,T},"manifest coverage")
    require(required <= set(j),"required files absent")
    for name,digest in j.items():
        require(type(digest) is str and re.fullmatch(r"[a-f0-9]{64}",digest),"malformed digest")
        require(sha(members[name])==digest,"member mismatch: "+name)
    return {name:sha(b) for name,b in members.items()}

def archive(path,pins=PINS):
    path=pathlib.Path(path)
    raw=path.read_bytes()
    require(sha(raw)==pins[0],"archive pin mismatch")
    members={}
    with zipfile.ZipFile(path) as z:
        require(len(z.infolist())<=1000,"entry cap")
        require(sum(i.file_size for i in z.infolist())<=64*2**20,"expanded size cap")
        for i in z.infolist():
            name=i.filename
            p=pathlib.PurePosixPath(name)
            require(name and name==p.as_posix() and not p.is_absolute() and ".." not in p.parts and "\\" not in name,"bad archive path")
            require(name not in members and not i.is_dir(),"duplicate or directory")
            mode=(i.external_attr>>16)
            require(not stat.S_ISLNK(mode) and stat.S_IFMT(mode) in {0,stat.S_IFREG} and not mode&0o111,"nonregular/executable")
            members[name]=z.read(i)
    return verify_members(members,pins)

def snapshot(root):
    root=pathlib.Path(root)
    require(not root.is_symlink(),"symlink root")
    snap={}
    for p in root.rglob("*"):
        require(not p.is_symlink(),"symlink within inputs")
        if p.is_dir(): continue
        require(p.is_file(),"nonregular input")
        snap[p.relative_to(root).as_posix()]=sha(p.read_bytes())
    return snap

def verify_unchanged(root, expected):
    require(snapshot(root)==expected,"immutable input mismatch after child")

def main():
    import sys
    snap=archive(sys.argv[1])
    verify_unchanged(sys.argv[2],snap)
    print(json.dumps({"status":"INTEGRITY_ONLY_PASS","entries":len(snap),"mathematical_gate":False},sort_keys=True))

if __name__=="__main__":
    main()
