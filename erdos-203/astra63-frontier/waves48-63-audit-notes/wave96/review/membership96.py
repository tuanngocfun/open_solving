#!/usr/bin/env python3
"""Reconstruct public period cohorts and verify W96 typed digest pins."""
from pathlib import Path
from itertools import combinations
import hashlib, json, subprocess, tempfile, sys, math
waves, incoming = map(Path, sys.argv[1:3])
sys.path.insert(0, str(incoming))
import w96_canonical_membership as w
def require(condition, message):
    if not condition:
        raise RuntimeError(message)
def read(p): return json.loads((waves/p).read_text())
def unique(l):
    require(all(type(x) is int and x > 0 for x in l) and len(l)==len(set(l)), 'IDs')
    return set(l)
def disjoint(sets): return all(a.isdisjoint(b) for a,b in combinations(sets,2))
def serialize(s): return ''.join(f'{i}\n' for i in sorted(s)).encode()
def hash_bytes(b): return hashlib.sha256(b).hexdigest()
def max_factor(n):
    last=1
    for d in range(2,math.isqrt(n)+1):
        while n % d == 0:
            last=d; n//=d
        if d*d>n: break
    return max(last,n)
base=waves/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
parts=[unique([int(v) for v in (base/f's{i}_ge100.txt').read_text().split()]) for i in (17,18,19)]
require([len(x) for x in parts]==[183,182,192] and disjoint(parts),'shards')
U=set.union(*parts)
w89=read('wave89/review/cohort_reconciliation.json')
A=unique(w89['certified85'])
B=unique([r['L'] for r in read('wave90/review/final_numeric_join.json')['rows']])
C=unique([r['L'] for r in read('wave91/review/direction.json')['rows'] if r['passed'] is True])
D=unique([r['L'] for r in read('wave92/review/direction.json')['rows'] if r['passed'] is True])
require([len(s) for s in [A,B,C,D]]==[85,45,22,8] and disjoint([A,B,C,D]),'receipt partition')
claims=unique(w89['claimed213']); cert=A|B|C|D; inherited=A|B|C
require(cert <= claims <= U,'inclusion')
remaining=U-cert; unresolved=claims-cert; others=U-claims
rank=sorted(claims-inherited,key=lambda n:(max_factor(n),n))
require(len(rank)==61 and set(rank[:8])==D,'rank')
batch=dict(zip(('1A','1B','1C','tail'),(rank[:8],rank[8:20],rank[20:24],rank[24:])))
j=read('wave92/review/join.json')
sets=dict(canonical=U,inherited=inherited,canary=D,finite_union=cert,remaining=remaining,unverified_claims=unresolved,outside_claims=others)
require(all(unique(j['ids'][k])==s and j['counts'][k]==len(s) for k,s in sets.items()),'join sets')
require(j['batches']==batch and j['largest_prime']==[max_factor(n) for n in rank],'rank order')
role={w.JOIN_ID_TO_ROLE[k]:s for k,s in sets.items()}|{w.JOIN_BATCH_TO_ROLE[k]:set(s) for k,s in batch.items()}|dict(W89_CERTIFIED_85=A,W90_CERTIFIED_45=B,W91_CERTIFIED_22=C)
actual={k:(len(s),hash_bytes(serialize(s)),'ID_LIST_SORTED_LF') for k,s in role.items()}
fold=(waves/'wave92/review/fold.tsv').read_bytes()
require(fold==(waves/'wave92/review/batch.tsv').read_bytes(),'fold/batch')
actual['W92_BATCH1A_GCD_8']=(len(fold.splitlines()),hash_bytes(fold),'TSV_L_HEX_GCD')
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'census'
    subprocess.run(['g++','-O3','-std=c++17',str(waves/'wave95/review/registry95_census.cpp'),'-o',str(exe)],check=True)
    data=subprocess.run([str(exe)],input=serialize(U),capture_output=True,check=True).stdout
rows=[tuple(map(int,line.split(b'\t'))) for line in data.splitlines()]
require(len(rows)==49240 and len({(l,p) for l,p,e in rows})==49240 and {l for l,p,e in rows}==U,'actual row counts')
require(all(L%e==0 and (p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1 for L,p,e in rows),'orders')
actual['MODERN_CENSUS_GE100_22M']=(len(rows),hash_bytes(data),'TSV_L_P_E')
require(set(actual)==set(w.PINNED_COHORT_DIGESTS),'roles')
for k,v in actual.items():
    p=w.PINNED_COHORT_DIGESTS[k]
    require(v==(p['count'],p['sha256'],p['format']),k)
ok,code,_=w.authenticate_join_object(j)
require(ok,code)
print(json.dumps(dict(actual=actual,counts={k:len(s) for k,s in sets.items()},canonical_join='PASS',largest_prime_order='independently matched',census_rows=len(rows),historical_status='unavailable, not subtracted'),indent=2,sort_keys=True))
