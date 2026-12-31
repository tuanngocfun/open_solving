#!/usr/bin/env python3
"""Independent W95 live gate adversary; no new period exclusions."""
import argparse, hashlib, json, pathlib, shutil, subprocess, sys, tempfile
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('source'); p.add_argument('bundle')
a=p.parse_args()
source=pathlib.Path(a.source).resolve(); bundle=pathlib.Path(a.bundle).resolve()
rcv=source/'w95_real_cert_verifier.py'
def run(args):
    r=subprocess.run([sys.executable,'-BO',*map(str,args)],capture_output=True,text=True,timeout=120)
    return {"exit_code":r.returncode,"result":json.loads(r.stdout),"stderr":r.stderr}
def tempbundle(root):
    for f in ("fold.tsv","batch.tsv","direction.json","join.json"):
        shutil.copyfile(bundle/f,root/f)
def write_json(path,obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
def update_gcd(root,obj,new_gcd):
    l=obj["rows"][0]["L"]
    lines=(root/'fold.tsv').read_text().splitlines()
    lines=[str(l)+'\t'+format(new_gcd,'x') if x.split('\t')[0]==str(l) else x for x in lines]
    raw=('\n'.join(lines)+'\n').encode()
    for fn in ('fold.tsv','batch.tsv'): (root/fn).write_bytes(raw)
    obj['gcd_sha256']=hashlib.sha256(raw).hexdigest()
    write_json(root/'direction.json',obj)
with tempfile.TemporaryDirectory(prefix='w95_independent_live_') as d:
    root=pathlib.Path(d); tempbundle(root)
    obj=json.loads((root/'direction.json').read_text())
    row=obj['rows'][0]
    true_gcd=int(row['gcd_hex'],16)
    # A complete, internally consistent replacement omits every prime.
    # This is not the incoming single-row deletion mutation.
    row.update(gcd_hex='0x1',residual_hex='0x1',known=[],bins=[],selected_primes=[],
               global_known_mass='0',directional_known='0',tail='0',bound='0',margin='1')
    update_gcd(root,obj,1)
    out={'forged_full_gcd':{'L':row['L'],'true_claim_bitlength':true_gcd.bit_length(),
         'changed_gcd':1,'recomputed_fold_sha256':obj['gcd_sha256'],
         'real_cert_verifier':run([rcv,'--verify-dir',root]),
         'gate_peer':run([source/'w95_gate_peer_validator.py','--real-dir',root])}}
    # Authentic join sets are not pinned by verify_join_json. Replace one
    # inherited id with an unrelated positive id in inherited+finite+canonical.
    tempbundle(root); join=json.loads((root/'join.json').read_text())
    old=join['ids']['inherited'][0]; new=999999999
    if new in join['ids']['canonical']: raise RuntimeError('collision')
    for k in ('canonical','inherited','finite_union'):
        join['ids'][k]=[new if v==old else v for v in join['ids'][k]]
    write_json(root/'join.json',join)
    out['forged_canonical_membership']={'old':old,'new':new,'real_cert_verifier':run([rcv,'--verify-dir',root]),'gate_peer':run([source/'w95_gate_peer_validator.py','--real-dir',root])}
    print(json.dumps(out,indent=2,sort_keys=True))
