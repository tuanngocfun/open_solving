#!/usr/bin/env python3
"""Bounded eight-certificate W92 replay; never authorizes Batch 1B.
Usage: python -B bounded94.py PATH_TO_WAVES [--check-artifacts DIRECTORY]
The check-artifacts option checks existing bytes, not their freshness.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

W92 = "wave92/review"
W91 = "wave91/review"
PERIODS = "wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs"
PINS = {
    W92+"/direct.py":"351456893fe015d22616f1b0e9350630f57aed4ff677c4504109f8e812afd1b7",
    W92+"/fold.py":"688cf84642757993470ccb64ab719ae5c8c9aab7e16f3ac2afec1ed553846111",
    W92+"/direction.py":"54ec0215e88ec01c9ab27f612e198217dba410af41f44c59b1bac2efd1d57f35",
    W92+"/peer.py":"c66ba42827cff94a9639f94f59d0a6f58cfb90ca97bbfeaaab410c91c3bed56c",
    W92+"/join.py":"d239f5ba04888b781a31275e44011f7bc0f160cccd5b4f3106b4a727f18ddf31",
    W92+"/fold.tsv":"631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9",
    W92+"/batch.tsv":"631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9",
    W92+"/direction.json":"7695b927bfd27902624763ac657b7b0f4659c44480526a40b497c86c39417f96",
    W92+"/join.json":"4a648b0ce8b3f5245295536da4e63318488b7a981caab9a285b158ea86f9f582",
    W91+"/join.json":"535f565a99cccb91e34ed5f3a492dc8717e04703dc38a0a9e4e9e8248c611acf",
    W91+"/cohort.json":"7b1dc743c0e2d23515b08a5ac0ab9761574fc19b1e455d0faccc00d97075193a",
    "wave90/review/provenance_census.cpp":"72a06a17a375cb87d9be8518a560c9850640a839fa26076911b3d2f9572b3331",
    PERIODS+"/s17_ge100.txt":"563981f151b39b70ef0484d30436ac6ff7d1cc083e6ba0a7b5829ec045b481d9",
    PERIODS+"/s18_ge100.txt":"05d7ae8c06f9a3182de200fefe4ff7453d178b955580c5bff7e32e108f4d59eb",
    PERIODS+"/s19_ge100.txt":"813b616714d23d41a3dd6e7c70009293c528183eef86df233dcde21a38cdccf4",
}
CENSUS = "fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d"
IDS = [10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800]
EXPECTED_COUNTS = dict(canonical=557,inherited=152,canary=8,finite_union=160,remaining=397,unverified_claims=53,outside_claims=344)
SUMMARY = "PASS 8 known 768 residual 6 bins 6 worst 209171/234600 10322400"
REJECTS = ["normal","selected_primes","bound","margin","tail","c","first","residual_hex","known","L","passed"]

def require(condition, key):
    if not condition:
        raise ValueError(key)

def read_pin(path, expected):
    require(path.is_file() and not path.is_symlink(), "not regular input: "+path.name)
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest()==expected, "digest mismatch: "+path.name)
    return data

def copy_pinned(waves, copy):
    for filename,digest in PINS.items():
        data=read_pin(waves/filename,digest)
        dest=copy/filename
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(data)

def verify_artifacts(root):
    """Authenticate checked bytes, without implying a fresh calculation."""
    result = {}
    for filename in ("fold.tsv","batch.tsv","direction.json","join.json"):
        result[filename] = read_pin(root/filename,PINS[W92+"/"+filename])
    result["census.tsv"] = read_pin(root/"census.tsv",CENSUS)
    require(result["fold.tsv"]==result["batch.tsv"],"fold != batch")
    d=json.loads(result["direction.json"])
    require([x["L"] for x in d["rows"]]==IDS,"ordered IDs")
    join=json.loads(result["join.json"])
    require(join["counts"]==EXPECTED_COUNTS,"cohort counts")
    s={k:set(v) for k,v in join["ids"].items()}
    require(all(len(s[k])==n and len(join["ids"][k])==n for k,n in EXPECTED_COUNTS.items()),"ID cardinalities")
    require(not s["inherited"]&s["canary"] and s["finite_union"]==s["inherited"]|s["canary"],"certified union")
    require(not s["unverified_claims"]&s["outside_claims"] and s["remaining"]==s["unverified_claims"]|s["outside_claims"],"remaining union")
    require(not s["finite_union"]&s["remaining"] and s["canonical"]==s["finite_union"]|s["remaining"],"canonical partition")

def replay(waves):
    with tempfile.TemporaryDirectory(prefix="bounded94-") as td:
        root=Path(td)
        a=root/"waves"
        copy_pinned(waves,a)
        work=root/"replay"
        work.mkdir()
        for f in ("fold.py","direct.py","direction.py","peer.py","join.py","batch.tsv"):
            shutil.copyfile(a/W92/f,work/f)
        env=dict(os.environ,LC_ALL="C",PYTHONDONTWRITEBYTECODE="1")
        def run(*cmd):
            p=subprocess.run(cmd,cwd=work,env=env,text=True,capture_output=True,check=False)
            require(p.returncode==0 and not p.stderr.strip(),"command failed: "+str(cmd[0])+": "+p.stderr[-2000:])
            return p.stdout
        py=(sys.executable,"-B")
        version=run(*py,"-c","import gmpy2; print(gmpy2.version(),gmpy2.mp_version())")
        print("GMP",version.strip(),flush=True)
        periods=[]
        for n in (17,18,19):
            periods.extend(map(int,(a/PERIODS/f"s{n}_ge100.txt").read_text().split()))
        require(len(periods)==len(set(periods))==557,"canonical period count")
        period_data="".join(f"{x}\n" for x in sorted(periods)).encode()
        run("g++","-std=c++17","-O3",str(a/"wave90/review/provenance_census.cpp"),"-o",str(root/"regen"))
        p=subprocess.run([str(root/"regen")],input=period_data,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
        require(not p.stderr,"census stderr")
        (work/"census.tsv").write_bytes(p.stdout)
        read_pin(work/"census.tsv",CENSUS)
        print("Census SHA matched",flush=True)
        run(*py,str(work/"fold.py"))
        read_pin(work/"fold.tsv",PINS[W92+"/fold.tsv"])
        direct=run(*py,str(work/"direct.py"),str(a/W91/"cohort.json")).splitlines()
        require(len(direct)==11 and sorted(int(row.split()[0]) for row in direct[:8])==sorted(IDS)
                and direct[8:]==["18 mutations rejected","fold.tsv 8/8","batch.tsv 8/8"],"direct output")
        print("Fold/direct 8/8; 18 direct mutations rejected",flush=True)
        run(*py,str(work/"direction.py"),str(work/"census.tsv"))
        read_pin(work/"direction.json",PINS[W92+"/direction.json"])
        out=run(*py,str(work/"peer.py"),str(work/"census.tsv"),str(work/"direction.json")).splitlines()
        require(len(out)==20 and [int(line.split()[0]) for line in out[:8]]==IDS and out[8]==SUMMARY
                and out[9:]==["REJECT "+x for x in REJECTS],"peer output")
        print(SUMMARY+"; 11 peer mutations rejected",flush=True)
        run(*py,str(work/"join.py"),str(a))
        verify_artifacts(work)
        print("Join pinned; conditional cohort 160/557, remaining 397",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("waves",type=Path)
    p.add_argument("--check-artifacts",type=Path)
    args=p.parse_args()
    try:
        if args.check_artifacts is not None:
            for rel,pin in PINS.items():
                read_pin(args.waves/rel,pin)
            verify_artifacts(args.check_artifacts)
            print("PASS PINNED_ARTIFACTS_ONLY_NOT_FRESH")
        else:
            replay(args.waves)
            print("PASS FRESH_BOUNDED_W92_BATCH1A_ONLY")
        print("NO_NEW_EXCLUSIONS; NO_BATCH1B_CLEARANCE; NO_HISTORICAL_PROVENANCE_OR_H3_CLOSURE")
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print("FAIL",exc,file=sys.stderr)
        return 1
    return 0
if __name__=="__main__":
    sys.exit(main())
