#!/usr/bin/env python3
"""Reconstruct W95 public scope from actual checked-in memberships / fresh census.
Usage: python -BO registry95.py WAVES SOURCE
"""
from pathlib import Path
from itertools import combinations
import ast, hashlib, json, subprocess, tempfile, sys
A,S=map(Path,sys.argv[1:])
def check(ok,reason):
    if not ok: raise ValueError(reason)
def j(f): return json.loads((A/f).read_text())
def ids(xs):
    check(len(set(xs))==len(xs) and all(type(i) is int and i>0 for i in xs),'invalid IDs')
    return set(xs)
def digest(b):return hashlib.sha256(b).hexdigest()
def serial(x):return ('\n'.join(map(str,sorted(x)))+'\n').encode()
archive=A/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
shards=[ids(list(map(int,(archive/f's{i}_ge100.txt').read_text().split()))) for i in (17,18,19)]
check([len(s) for s in shards]==[183,182,192] and not any(x&y for x,y in combinations(shards,2)),'shard totals')
U=set.union(*shards)
w89=j('wave89/review/cohort_reconciliation.json')
w90=j('wave90/review/final_numeric_join.json')
w91=j('wave91/review/direction.json')
w92=j('wave92/review/direction.json')
J=j('wave92/review/join.json')
A85=ids(w89['certified85'])
B45=ids([r['L'] for r in w90['rows']])
C22=ids([r['L'] for r in w91['rows'] if r['passed'] is True])
D8=ids([r['L'] for r in w92['rows'] if r['passed'] is True])
check([len(x) for x in [A85,B45,C22,D8]]==[85,45,22,8],'receipt counts')
check(not any(x&y for x,y in combinations([A85,B45,C22,D8],2)),'cohort overlap')
check(C22==ids(j('wave91/review/cohort.json')['prior22']),'W91 receipt differs plan')
check(B45==ids(j('wave90/review/cohort_peer.json')['new_45_ids']),'W90 receipt differs peer')
I=A85|B45|C22; C=I|D8; claims=ids(w89['claimed213'])
check(C<=claims<=U,'not nested')
T=claims-C; O=U-claims; R=U-C
joins={'canonical':U,'inherited':I,'canary':D8,'finite_union':C,'remaining':R,'unverified_claims':T,'outside_claims':O}
for k,v in joins.items():check(ids(J['ids'][k])==v and J['counts'][k]==len(v),'join '+k)
b=[ids(J['batches'][k]) for k in ('1A','1B','1C','tail')]
check([len(x) for x in b]==[8,12,4,37] and not any(x&y for x,y in combinations(b,2)) and b[0]==D8 and set.union(*b[1:])==T,'batch partition')
roles={'CANONICAL_GE100_557':U,'W89_CERTIFIED_85':A85,'W90_CERTIFIED_45':B45,'W91_CERTIFIED_22':C22,'W92_BATCH1A_IDS_8':D8,'CERTIFIED_160':C,'OPEN_397':R,'W89_UNVERIFIED_53':T,'OTHER_OPEN_344':O,'BATCH_1B_12':b[1],'BATCH_1C_4':b[2],'TAIL_37':b[3]}
exp={k:(len(v),digest(serial(v)),'ID_LIST_SORTED_LF') for k,v in roles.items()}
fold=(A/'wave92/review/fold.tsv').read_bytes()
check(fold==(A/'wave92/review/batch.tsv').read_bytes(),'fold/batch')
gcd={}
for row in fold.splitlines():
    l,h=row.split(b'\t');L=int(l)
    check(L not in gcd and format(int(h,16),'x').encode()==h,'bad GCD row')
    gcd[L]=int(h,16)
check(set(gcd)==D8 and all(gcd[r['L']]==int(r['gcd_hex'],16) for r in w92['rows']),'GCD/direction join')
exp['W92_BATCH1A_GCD_8']=(8,digest(fold),'TSV_L_HEX_GCD')
with tempfile.TemporaryDirectory() as t:
    exe=Path(t)/'census'
    subprocess.run(['g++','-O3','-std=c++17',str(Path(__file__).with_name('registry95_census.cpp')),'-o',str(exe)],check=True,capture_output=True)
    table=subprocess.run([str(exe)],input=serial(U),check=True,capture_output=True).stdout
rows=[tuple(map(int,x.split(b'\t'))) for x in table.splitlines()]
check(len(rows)==49240 and len({(l,p) for l,p,e in rows})==len(rows) and {l for l,p,e in rows}==U,'census counts')
check(all(p>=5 and p<=22000000 and l%e==0 and (p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1 for l,p,e in rows),'census congruences')
exp['MODERN_CENSUS_GE100_22M']=(len(rows),digest(table),'TSV_L_P_E')
exp['LEGACY_PROXY_748_READONLY']=(748,None,'HISTORICAL_UNAVAILABLE')
source=ast.parse((S/'w95_issue3_provenance_verifier.py').read_text());reg=None
for node in source.body:
    if isinstance(node,ast.Assign) and any(isinstance(k,ast.Name) and k.id=='CANONICAL_REGISTRY' for k in node.targets):reg=ast.literal_eval(node.value)
check(reg is not None and set(reg)==set(exp),'registry role coverage')
for k,(n,h,f) in exp.items():
    got=reg[k];check((got['count'],got['sha256'],got['format'])==(n,h,f),'wrong W95 pin '+k)
old=j('wave94/review/census94.json')['registry']
for k,(n,h,f) in exp.items():check(old[k]['sha256']==h,'W94 comparison '+k)
print(json.dumps({'partition':{k:len(v) for k,v in joins.items()},'verified_metadata':len(exp),'authenticated_current_roles':14,'historical_role':{'count':748,'sha256':None,'state':'UNSUBTRACTED'},'registry':exp,'census_rows':len(rows),'scope':'public membership and regenerated census only; no new proof'},indent=2,sort_keys=True))
