#!/usr/bin/env python3
"""Independent Wave 84 Git-object/worktree pin and public-ID reconciliation."""
import ast, hashlib, json, subprocess, sys
from pathlib import Path
repo, source = map(Path, sys.argv[1:3])
head = subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'], text=True).strip()
def require(ok, msg):
    if not ok:
        raise ValueError(msg)
require(head=='9bc26314f58b79f950fc30ef8277b8be8708ad64','checkout head')
def sha(raw):
    return hashlib.sha256(raw).hexdigest()
tree = ast.parse((source/'external_preflight_w84.py').read_text())
decl = next(node.value for node in tree.body if isinstance(node, ast.Assign) and any(isinstance(t,ast.Name) and t.id=='TRANSITIVE_PINS' for t in node.targets))
require(isinstance(decl, ast.Dict),'literal pins')
pairs = [(ast.literal_eval(k),ast.literal_eval(v)) for k,v in zip(decl.keys,decl.values)]
require(len(pairs)==len(dict(pairs))==766,'pin cardinality')
prefix='erdos-203/astra63-frontier/waves48-63-audit-notes/'
requests = ''.join(head+':'+prefix+p+'\n' for p,d in pairs)
proc = subprocess.run(['git','-C',str(repo),'cat-file','--batch'], input=requests.encode(),capture_output=True, check=True)
i=0
for path,expected in pairs:
    j=proc.stdout.index(b'\n',i)
    header=proc.stdout[i:j].split()
    require(len(header)==3 and header[1]==b'blob', ('git blob',path,header))
    length=int(header[2]); blob=proc.stdout[j+1:j+1+length]
    require(proc.stdout[j+1+length:j+2+length]==b'\n','blob record')
    i=j+2+length
    require(sha(blob)==expected and sha((repo/prefix/path).read_bytes())==expected, path)
require(i==len(proc.stdout),'unexpected batch bytes')
base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
pdir=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
shards=[]
for k in (17,18,19):
    vals=[int(x) for x in (pdir/f's{k}_ge100.txt').read_text().split()]
    require(vals==sorted(set(vals)), ('duplicate/unordered shard',k))
    shards.append(set(vals))
allids=set.union(*shards)
require(len(allids)==sum(map(len,shards))==557,'public shard count')
ledger=json.loads((source/'WAVES_48_TO_84_DELTA_LEDGER.json').read_text())
prior={10057320,10515600,10932480,10467600,10608840,10701900,10443840,10632600,10930920,10292040,10455984,10260000,10167300}
new={10879920,10068480,10044000,10728900,10350000,10838880,10174500,10532160,10592400,10627200}
require(prior.isdisjoint(new) and (prior|new)<=allids,'ID join')
manifest={}
for wave,kind,n in ((82,'source',14),(82,'review',71),(83,'source',14),(83,'review',86)):
    d=base/f'wave{wave}'/kind
    rows=[line.split(maxsplit=1) for line in (d/'SHA256SUMS.txt').read_text().splitlines()]
    require(len(rows)==n and len({x[1] for x in rows})==n,'manifest count')
    for digest,path in rows:
        require(sha((d/path).read_bytes())==digest,('manifest',path))
    manifest[f'wave{wave}_{kind}']=n
cert_raw=(base/'wave79/source/w79_t07_residual_certs.json').read_bytes()
require(sha(cert_raw)=='2f12827c8fdefe9292fe04ee79ab35619e53df2a180ae7388f9b0a157dc40a96','cert sha')
def unique_json(pairs):
    require(len(pairs)==len(dict(pairs)),'duplicate json keys')
    return dict(pairs)
cert=json.loads(cert_raw,object_pairs_hook=unique_json)
import math
from sympy import isprime
counts={'nodes':0}
roots=set()
def verify_node(node,n):
    counts['nodes']+=1
    require(int(node['n'])==n and node['bits']==n.bit_length(),'node')
    if node['method']=='det_mr_64':
        require(n<2**64 and isprime(n),'prime leaf')
        return
    require(node['method']=='pocklington_n_minus_1','method')
    fac={int(q):e for q,e in node['nm1_factors'].items()}
    require(math.prod(q**e for q,e in fac.items())==n-1,'complete n-1')
    for q in fac:
        a=node['witnesses'][str(q)]
        require(pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//q,n)-1,n)==1,'Lucas')
        verify_node(node['sub_certs'][str(q)],q)
for row in cert['row_factorizations']:
    fac={int(q):e for q,e in row['factors'].items()}
    require(math.prod(q**e for q,e in fac.items())==int(row['residual']),'residual product')
    roots.update(fac)
large={q for q in roots if q>=2**64}
require(set(map(int,cert['pocklington_certs_gt64']))==large,'large coverage')
for q in roots-large:
    require(isprime(q),'small root prime')
for q in large:
    verify_node(cert['pocklington_certs_gt64'][str(q)],q)
require(len(roots)==90 and counts['nodes']==100,'cert counters')
print(json.dumps({'status':'PASS','pinned_head':head,'git_and_worktree_pins':len(pairs),'public_shard_counts':list(map(len,shards)),'public_total':len(allids),'prior_count':len(prior),'new_count':len(new),'union_count':len(prior|new),'outside_pilot':len(allids-(prior|new)),'manifests':manifest,'cert_residuals':len(cert['row_factorizations']),'prime_roots':len(roots),'small':len(roots-large),'large':len(large),'recursive_nodes':counts['nodes']},indent=2))
