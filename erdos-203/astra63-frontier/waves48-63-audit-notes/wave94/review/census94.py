#!/usr/bin/env python3
"""Independent membership and typed digest audit. Usage: python census94.py WAVES CENSUS W94_SOURCE."""
import collections, hashlib, itertools, json, pathlib, re, sys
from functools import lru_cache
from math import isqrt
from fractions import Fraction

waves, census, src = map(pathlib.Path, sys.argv[1:])
def need(cond, label):
    if not cond:
        raise ValueError(label)

def digest(data):
    return hashlib.sha256(data).hexdigest()
def idbytes(vals):
    return ("".join(f"{n}\n" for n in sorted(vals))).encode("ascii")
def readjson(p):
    return json.loads(p.read_text())
def unique(vals, n, label):
    need(len(vals)==n and all(type(v) is int and v>0 for v in vals) and len(set(vals))==n,label)
    return set(vals)

shards = waves/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
rawsets = [unique([int(s) for s in (shards/f"s{i}_ge100.txt").read_text().splitlines()],n,f"shard{i}") for i,n in [(17,183),(18,182),(19,192)]]
U=set.union(*rawsets)
need(len(U)==557,'disjoint shard union')
report={'scope':'membership and exact validation of displayed rows, not proof of exclusions or historical provenance','raw_shards':{f's{i}':{'count':len(v),'sha256':digest((shards/f's{i}_ge100.txt').read_bytes())} for i,v in zip((17,18,19), rawsets)}}
c89=readjson(waves/'wave89/review/cohort_reconciliation.json')
c90=readjson(waves/'wave90/review/cohort_peer.json')
c91=readjson(waves/'wave91/review/join.json')
c92=readjson(waves/'wave92/review/join.json')
d92=readjson(waves/'wave92/review/direction.json')
P=unique(c89['certified85'],85,'W89 prior')
A=unique([r['L'] for r in readjson(waves/'wave90/review/final_numeric_join.json')['rows']],45,'W90 arithmetic row identity')
need(A==set(c90['new_45_ids']),'W90 membership vs arithmetic')
B=unique(readjson(waves/'wave91/review/cohort.json')['prior22'],22,'W91 new')
C=unique([r['L'] for r in d92['rows']],8,'W92 canary direction')
need(P | A | B | C <= U and all(not (a&b) for a,b in itertools.combinations((P,A,B,C),2)),'160 disjoint cohort')
cert=P|A|B|C
claims=unique(c89['claimed213'],213,'prior claims')
need(cert <= claims,'certified within claims')
pending=claims-cert
other=U-claims
remaining=U-cert
need(len(cert)==160 and len(pending)==53 and len(other)==344 and remaining==pending|other and not(pending&other),'partition')
for role, vals in {'canonical':U,'inherited':P|A|B,'canary':C,'finite_union':cert,'remaining':remaining,'unverified_claims':pending,'outside_claims':other}.items():
    need(unique(c92['ids'][role],len(vals),role)==vals and c92['counts'][role]==len(vals),'W92 role '+role)
need(set(c91['ids']['finite_union'])==P|A|B,'W91 cumulative')
batches={k:unique(v,n,k) for k,v,n in [(k,c92['batches'][k],n) for k,n in [('1A',8),('1B',12),('1C',4),('tail',37)]]}
need(batches['1A']==C and set.union(*[batches[x] for x in ['1B','1C','tail']])==pending and all(not(a&b) for a,b in itertools.combinations(batches.values(),2)),'batch partition')
roles={'CANONICAL_GE100_557':U,'W89_CERTIFIED_85':P,'W90_CERTIFIED_45':A,'W91_CERTIFIED_22':B,'W92_BATCH1A_IDS_8':C,'CERTIFIED_160':cert,'OPEN_397':remaining,'W89_UNVERIFIED_53':pending,'OTHER_OPEN_344':other,'BATCH_1B_12':batches['1B'],'BATCH_1C_4':batches['1C'],'TAIL_37':batches['tail']}
registry={k:{'schema':'sorted unique positive decimal IDs, LF final newline','count':len(v),'sha256':digest(idbytes(v))} for k,v in roles.items()}
report['registry']=registry
# Replay the 22M regenerated census, validating all displayed rows. No completeness claim
# is made from row checks: completeness separately requires replay of generation.
raw=census.read_bytes()
rows=[tuple(map(int,line.split(b'\t'))) for line in raw.splitlines()]
need(all(len(row)==3 for row in rows),'census 3 columns')
need(len(rows)==49240 and len({(L,p) for L,p,e in rows})==49240,'census unique incidences')
need({L for L,p,e in rows}==U,'census period set')
@lru_cache(maxsize=None)
def isprime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
@lru_cache(maxsize=None)
def divisors(e):
    ds=[]
    n=e
    d=2
    while d*d<=n:
        if n%d==0:
            ds.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: ds.append(n)
    return ds
@lru_cache(maxsize=None)
def check_order(p,e):
    return pow(2,e,p)==pow(3,e,p)==1 and all(not(pow(2,e//q,p)==pow(3,e//q,p)==1) for q in divisors(e))
for L,p,e in rows:
    need(5<=p<=22000000 and isprime(p) and e>0 and L%e==0 and (p-1)%e==0 and check_order(p,e),'census row invalid')
by_l=collections.defaultdict(dict)
for L,p,e in rows: by_l[L][p]=e
for r in d92['rows']:
    known={p:e for p,e,v in r['known']}
    need(known==by_l[r['L']],'W92 known census join')
report['census']={'sha256':digest(raw),'rows':len(rows),'periods':len(U),'unique_prime_order_pairs':len({(p,e) for L,p,e in rows}),'unique_primes':len({p for L,p,e in rows}),'canary_known_incidences':sum(len(by_l[l]) for l in C),'row_checks':'all 49240 distinct (L,p) rows satisfy prime/cutoff/joint minimal order and period divisibility; not completeness alone'}
registry['MODERN_CENSUS_GE100_22M']={'schema':'three TSV columns L,p,e; p-major generation','count':len(rows),'sha256':digest(raw)}
f=(waves/'wave92/review/fold.tsv').read_bytes()
fold= [int(line.split(b'\t')[0]) for line in f.splitlines()]
need(unique(fold,8,'fold ids')==C and f==(waves/'wave92/review/batch.tsv').read_bytes(),'GCD cohort')
registry['W92_BATCH1A_GCD_8']={'schema':'two TSV columns L,hex(GCD)','count':len(fold),'sha256':digest(f)}
registry['LEGACY_PROXY_748_READONLY']={'schema':'unavailable original historical evidence','count_claimed':748,'sha256':None,'status':'UNSUBTRACTED; no inferred membership'}
playbook=(src/'WAVE94_REAL_CERT_PLAYBOOK.md').read_text()
report['playbook_digest_matches']={}
for name,key in [('Census TSV','MODERN_CENSUS_GE100_22M'),('Certified160','CERTIFIED_160'),('Pending53','W89_UNVERIFIED_53'),('Batch1B_12','BATCH_1B_12'),('Batch1C_4','BATCH_1C_4'),('Tail_37','TAIL_37'),('Other344','OTHER_OPEN_344')]:
    h=re.search(r'`'+name+r'`: `([a-f0-9]{64})`',playbook).group(1)
    result={'pinned':h,'actual_sorted_ids_or_raw':registry[key]['sha256'],'matches':h==registry[key]['sha256']}
    if name.startswith('Batch') or name=='Tail_37':
        key2={'Batch1B_12':'1B','Batch1C_4':'1C','Tail_37':'tail'}[name]
        rank_hash=digest("".join(f"{n}\n" for n in c92['batches'][key2]).encode('ascii'))
        result['actual_rank_order']=rank_hash; result['matches_rank_order']=h==rank_hash
    report['playbook_digest_matches'][name]=result
# Extract default registry literals statically to avoid executing target source.
import ast
tree=ast.parse((src/'w94_issue3_provenance_verifier.py').read_text())
incoming=next(ast.literal_eval(node.value) for node in tree.body if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='CANONICAL_RECORDS' for t in node.targets))
report['incoming_record_comparison']={k:{'claimed_count':v['expected_count'],'incoming_digest':v['pinned_sha256'],'actual_typed_records_matching_digest':[{'role':role,'count':spec.get('count')} for role,spec in registry.items() if spec.get('sha256')==v['pinned_sha256']],'correct_digest':registry[{'W92_BATCH1A_8':'W92_BATCH1A_GCD_8'}.get(k,k)]['sha256']} for k,v in incoming.items()}
print(json.dumps(report,indent=2,sort_keys=True))
