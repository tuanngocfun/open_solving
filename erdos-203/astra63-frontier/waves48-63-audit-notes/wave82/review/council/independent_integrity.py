#!/usr/bin/env python3
"""Independent archive, pinned Git bytes, factorization, and Lucas proof checks."""
import argparse, ast, hashlib, math, pathlib, json, subprocess, zipfile
from collections import Counter, defaultdict
def check(condition, label):
    if not condition: raise ValueError(label)
def sha(raw): return hashlib.sha256(raw).hexdigest()
def no_duplicates(pairs):
    d={}
    for k,v in pairs:
        check(k not in d,"duplicate key")
        d[k]=v
    return d
def load(raw): return json.loads(raw,object_pairs_hook=no_duplicates)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--repo",type=pathlib.Path,required=True)
    parser.add_argument("--source",type=pathlib.Path,required=True)
    parser.add_argument("--zip",type=pathlib.Path,required=True)
    parser.add_argument("--out",type=pathlib.Path,required=True)
    args=parser.parse_args()
    repo=args.repo; source=args.source
    head=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip()
    ast_source=ast.parse((source/"external_preflight_w82.py").read_bytes())
    pins=next(ast.literal_eval(n.value) for n in ast_source.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="TRANSITIVE_PINS" for t in n.targets))
    check(len(pins)==577,"pin count")
    pins={f"erdos-203/astra63-frontier/waves48-63-audit-notes/{p}":v for p,v in pins.items()}
    # Direct blob data from Git's object database, rather than trusting checkout only.
    req=''.join(f"{head}:{p}\n" for p in pins).encode()
    blobstream=subprocess.run(["git","-C",str(repo),"cat-file","--batch"],input=req,stdout=subprocess.PIPE,check=True).stdout
    pos=0
    for p,digest in pins.items():
        end=blobstream.index(b"\n",pos); hdr=blobstream[pos:end].split()
        check(len(hdr)==3 and hdr[1]==b"blob","git entry")
        size=int(hdr[2]); raw=blobstream[end+1:end+1+size]
        check(blobstream[end+1+size:end+2+size]==b"\n","git separator")
        pos=end+size+2
        check(sha(raw)==digest and raw==(repo/p).read_bytes(),f"pin {p}")
    check(pos==len(blobstream),"git bytes exhaustion")
    out={"head":head,"pins":len(pins)}
    with zipfile.ZipFile(args.zip) as z:
        names=z.namelist()
        check(z.testzip() is None and len(set(names))==len(names)==15,"archive CRC/bijection")
        m={}
        for line in z.read("SHA256SUMS.txt").decode().splitlines():
            digest,name=line.split(maxsplit=1); name=name.removeprefix("./")
            check(name not in m,"archive manifest duplicate")
            m[name]=digest
        check(set(m)==set(names)-{"SHA256SUMS.txt"},"archive manifest equality")
        for name in m:
            raw=z.read(name);check(sha(raw)==m[name] and raw==(source/name).read_bytes(),"archive payload mismatch")
    out.update(zip_sha256=sha(args.zip.read_bytes()),archive_members=15,archive_payload_verified=len(m))
    base=repo/"erdos-203/astra63-frontier/waves48-63-audit-notes"
    cert=load((base/"wave79/source/w79_t07_residual_certs.json").read_bytes())
    from sympy import isprime
    roots=set(); total=0
    def recurse(node,n):
        nonlocal total
        total+=1
        check(int(node["n"])==n and node["bits"]==n.bit_length(),"node identity")
        if node["method"]=="det_mr_64":
            check(n<2**64 and isprime(n),"leaf")
            return
        check(node["method"]=="pocklington_n_minus_1","method")
        factors={int(q):e for q,e in node["nm1_factors"].items()}
        check(math.prod(q**e for q,e in factors.items())==n-1,"n-1 factorization")
        for q in factors:
            a=node["witnesses"][str(q)]
            check(pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//q,n)-1,n)==1,"Lucas condition")
            recurse(node["sub_certs"][str(q)],q)
    for row in cert["row_factorizations"]:
        factors={int(q):e for q,e in row["factors"].items()}
        check(math.prod(q**e for q,e in factors.items())==int(row["residual"]),"factorization")
        roots.update(factors)
    large={p for p in roots if p>=2**64}
    check(set(map(int,cert["pocklington_certs_gt64"]))==large,"large coverage")
    for p in roots-large:check(isprime(p),"small prime")
    for p in large:recurse(cert["pocklington_certs_gt64"][str(p)],p)
    out.update(residuals=len(cert["row_factorizations"]),prime_roots=len(roots),small=len(roots-large),large=len(large),nodes=total)
    for rel,num in [("source",14),("review",111)]:
        base81=base/"wave81"/rel
        m={}
        for line in (base81/"SHA256SUMS.txt").read_text().splitlines():
            digest,name=line.split(maxsplit=1);m[name.removeprefix("./")]=digest
        disk={str(p.relative_to(base81)) for p in base81.rglob("*") if p.is_file() and p!=(base81/"SHA256SUMS.txt") and "__pycache__" not in p.parts and p.suffix not in {".pyc",".pyo"}}
        check(len(m)==num and set(m)==disk,"manifest coverage")
        for p,d in m.items(): check(sha((base81/p).read_bytes())==d,"manifest digest")
        out[f"wave81_{rel}_verified"]=len(m)
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))
if __name__=="__main__":main()
