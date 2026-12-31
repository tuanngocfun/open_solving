#!/usr/bin/env python3
"""Reconstruct the public W97 receipt pins from committed W67/W89–92 streams."""
import hashlib,json,math,sys,tempfile,subprocess,itertools
from pathlib import Path
W=Path(sys.argv[1]); S=Path(sys.argv[2]); sys.path.insert(0,str(S))
import w97_manifest_binding as m

def require(cond,msg):
    if not cond:
        raise ValueError(msg)
def obj(path): return json.loads((W/path).read_text())
def uniq(arr):
    require(len(set(arr))==len(arr) and all(type(x)==int and x>0 for x in arr),'bad ID list')
    return set(arr)
def hashb(b): return hashlib.sha256(b).hexdigest()
def lf(xs): return ''.join(f'{n}\n' for n in xs).encode('ascii')
def lpf(n):
    a=1
    for d in range(2,math.isqrt(n)+1):
        while n%d==0: a=d;n//=d
        if d*d>n: break
    return max(a,n)
base=W/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
parts=[uniq([int(n) for n in (base/f's{i}_ge100.txt').read_text().split()]) for i in (17,18,19)]
require([len(x) for x in parts]==[183,182,192] and len(set.union(*parts))==557,'shards')
U=set.union(*parts)
w89=obj('wave89/review/cohort_reconciliation.json')
A=uniq(w89['certified85'])
B=uniq([row['L'] for row in obj('wave90/review/final_numeric_join.json')['rows']])
C=uniq([row['L'] for row in obj('wave91/review/direction.json')['rows'] if row['passed'] is True])
D=uniq([row['L'] for row in obj('wave92/review/direction.json')['rows'] if row['passed'] is True])
require([len(x) for x in (A,B,C,D)]==[85,45,22,8] and all(x.isdisjoint(y) for x,y in itertools.combinations((A,B,C,D),2)),'partition')
claims=uniq(w89['claimed213']); inherited=A|B|C; cert=inherited|D
require(cert<=claims<=U,'nested')
j=obj('wave92/review/join.json'); direction=obj('wave92/review/direction.json')
rank=sorted(claims-inherited,key=lambda L:(lpf(L),L))
batches=dict(zip(('1A','1B','1C','tail'),(rank[:8],rank[8:20],rank[20:24],rank[24:])))
require(j['batches']==batches and j['largest_prime']==[lpf(L) for L in rank],'order/LPF')
expectset=dict(canonical=U,inherited=inherited,canary=D,finite_union=cert,remaining=U-cert,unverified_claims=claims-cert,outside_claims=U-claims)
require(all(uniq(j['ids'][k])==v and j['counts'][k]==len(v) for k,v in expectset.items()),'join membership')
require([row['L'] for row in direction['rows']]==batches['1A'],'direction order')
roles=dict(CANONICAL_GE100_557=U,INHERITED_152=inherited,W89_CERTIFIED_85=A,W90_CERTIFIED_45=B,W91_CERTIFIED_22=C,W92_BATCH1A_IDS_8=D,CERTIFIED_160=cert,OPEN_397=U-cert,W89_UNVERIFIED_53=claims-cert,OTHER_OPEN_344=U-claims,BATCH_1B_12=set(batches['1B']),BATCH_1C_4=set(batches['1C']),TAIL_37=set(batches['tail']))
actual={k:dict(count=len(v),format='ID_LIST_SORTED_LF',sha256=hashb(lf(sorted(v)))) for k,v in roles.items()}
fold=(W/'wave92/review/fold.tsv').read_bytes();require(fold==(W/'wave92/review/batch.tsv').read_bytes(),'fold/batch')
actual['W92_BATCH1A_GCD_8']=dict(count=len(fold.splitlines()),format='TSV_L_HEX_GCD',sha256=hashb(fold))
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'census'
    subprocess.run(['g++','-O3','-std=c++17',str(W/'wave95/review/registry95_census.cpp'),'-o',str(exe)],check=True)
    raw=subprocess.run([str(exe)],input=lf(sorted(U)),capture_output=True,check=True).stdout
rows=[tuple(map(int,line.split(b'\t'))) for line in raw.splitlines()]
require(len(rows)==49240 and len({(L,p) for L,p,e in rows})==49240 and {L for L,p,e in rows}==U,'census actual row counts')
require(all(L%e==0 and (p-1)%e==0 and pow(2,e,p)==pow(3,e,p)==1 for L,p,e in rows),'census order checks')
actual['MODERN_CENSUS_GE100_22M']=dict(count=len(rows),format='TSV_L_P_E',sha256=hashb(raw))
require(actual==m.EXPECTED_15_ROLES,'15 role pins')
ordered={}
for b in m.ORDERED_BATCH_PLAN:
    xs=batches[b['batch_id']]; ps=[lpf(L) for L in xs]
    require(hashb(lf(xs))==b['ordered_lf_sha256'] and hashb(lf(sorted(xs)))==b['sorted_lf_sha256'] and len(xs)==b['count'] and min(ps)==b['lpf_min'] and max(ps)==b['lpf_max'],'batch pin')
    require(rank[b['slice_start']:b['slice_end']]==xs,'slice')
    ordered[b['batch_id']]=dict(count=len(xs),ordered_lf_sha256=hashb(lf(xs)),sorted_lf_sha256=hashb(lf(sorted(xs))),min=min(ps),max=max(ps))
largest=j['largest_prime']
require(m.LARGEST_PRIME_BINDING==dict(count=len(largest),min=min(largest),max=max(largest),int_list_lf_sha256=hashb(lf(largest)),canonical_json_sha256=hashb(json.dumps(largest,separators=(',',':')).encode('ascii'))),'largest prime binding')
fixtures={f:dict(size=(W/'wave92/review'/f).stat().st_size,sha256=hashb((W/'wave92/review'/f).read_bytes())) for f in ('join.json','direction.json','fold.tsv','batch.tsv')}
require(fixtures==m.CANONICAL_INPUT_BYTES,'fixture byte pins')
print(json.dumps(dict(status='PASS',roles=actual,ordered=ordered,largest_prime=m.LARGEST_PRIME_BINDING,fixtures=fixtures,historical='UNAVAILABLE, UNSUBTRACTED'),sort_keys=True,indent=2))
