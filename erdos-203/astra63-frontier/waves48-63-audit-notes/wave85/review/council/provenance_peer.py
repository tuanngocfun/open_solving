"""Independent W85 public identity and exact manifest inventory audit.
Never reconstruct private queues. No heavy GCD computation.
"""
from pathlib import Path
import argparse, hashlib, json, subprocess
from itertools import combinations

BASE = 'erdos-203/astra63-frontier/waves48-63-audit-notes'
HEAD = '3c8d5de9b4fe4302ebfb6fded8e3049ca567d705'
HISTORICAL = 748

def need(x, reason):
    if not x: raise ValueError(reason)

def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def check_manifest(path, expected, repo):
    out = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'): continue
        sha, rel = line.split(None, 1)
        rel = rel.lstrip('*')
        need(not Path(rel).is_absolute() and '..' not in Path(rel).parts, 'bad path')
        rel = Path(rel).as_posix()
        need(rel not in out, 'duplicate manifest member')
        f = path.parent / rel
        need(f.is_file() and digest(f) == sha, rel)
        declared = subprocess.check_output(['git','-C',str(repo),'show',HEAD+':'+f.relative_to(repo).as_posix()])
        need(hashlib.sha256(declared).hexdigest()==sha, 'git object differs '+rel)
        out[rel] = sha
    inventory = {p.relative_to(path.parent).as_posix() for p in path.parent.rglob('*') if p.is_file() and p != path}
    need(set(out)==inventory and len(out)==expected, 'manifest membership mismatch')
    return len(out)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--review', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a=ap.parse_args()
    repo=a.repo.resolve(); base=repo/BASE
    need(subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()==HEAD,'HEAD mismatch')
    manifests = {part:check_manifest(base/'wave84'/part/'SHA256SUMS.txt',cnt,repo) for part,cnt in [('source',14),('review',89)]}
    public=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
    pins={}
    for line in (public/'REPLAY_INPUTS_SHA256SUMS.txt').read_text().splitlines():
        sha,name,*_=line.split()
        if name.endswith(('ge100.txt','in95_100.txt')): pins[name]=sha
    sets={}
    for name,sha in pins.items():
        f=public/name
        need(digest(f)==sha,name)
        ids=[int(n) for n in f.read_text().split()]
        need(ids==sorted(set(ids)),name+' duplicated or unsorted')
        sets[name]=set(ids)
    need(len(sets)==6,'missing public groups')
    need(all(not x&y for x,y in combinations(sets.values(),2)), 'public collision')
    ge100=set.union(*(v for k,v in sets.items() if 'ge100' in k))
    need(len(ge100)==557 and sum(map(len,sets.values()))==1126,'counts')
    historical_proxy=ge100|sets['s17_in95_100.txt']
    need(len(historical_proxy)==HISTORICAL,'reported W63 count compatibility')
    ge=json.loads((a.review/'ge100/independent.json').read_text())
    bl=json.loads((a.review/'blocks/independent.json').read_text())
    new={r['L'] for r in ge['rows']}
    known={r['L'] for r in bl['exact_pack_flips']}
    need(len(new)==10 and len(known)==102 and new<=ge100 and known<=ge100 and not new&known,'new ID mismatch')
    for r in ge['rows']:
        need(r['L'] in sets[f"s{r['shard']}_ge100.txt"],'wrong GE shard')
    for r in bl['exact_pack_flips']:
        need(r['L'] in sets[f"s{r['shard']}_ge100.txt"],'wrong blocks shard')
    w64_s17=base/'wave67/provenance-w64/selected/wave_64/w64_s4/s17_in95_100_sb_w64.tsv'
    lines=w64_s17.read_text().splitlines()
    ids={int(line.split()[0]) for line in lines if line.split()[0].isdigit()}
    need(ids==sets['s17_in95_100.txt'], 'S17 claimed historical W64 delta identity mismatch')
    old_s19=base/'wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt'
    need(digest(old_s19)=='668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8','W62 S19 public digest')
    old_ids={int(n) for n in old_s19.read_text().split()}
    s19_gap=sets['s19_in95_100.txt']-old_ids
    need(len(old_ids)==106 and old_ids<=sets['s19_in95_100.txt'] and len(s19_gap)==85,'S19 gap')
    w79=json.loads((base/'wave79/review/finite/exact_support_certificate.json').read_text())
    cert_rows=w79['rows']
    need(len(cert_rows)==85 and {int(r['L']) for r in cert_rows}==s19_gap,'replacement certificates do not match gap')
    out={'status':'PASS','wave84_manifest_membership':manifests,'public_group_counts':{k:len(v) for k,v in sorted(sets.items())},'all_distinct':1126,'ge100_count':557,'new_verified_GCD_rows':len(new),'known_only_screens':len(known),'new_vs_screens_overlap':len(new&known),'new_ids_in_public_GE100':len(new&ge100),'screens_in_public_GE100':len(known&ge100),'W63_748_count_compatible_public_proxy_size':len(historical_proxy),'W64_S17_delta_identity_matches':len(ids),'historical_million_census_provenance':'not independently verified; public proxy not authenticated full historical per-period partition','historical_count_reduced':False,'S19_replacement_gap_ids_exactly_joined':len(s19_gap),'S19_originals_restored':False}
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))

if __name__=='__main__': main()
