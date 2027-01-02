"""Strictly check actual original C++ output: all 54 keys; 25 W74 expected + 12 W73 independent B/C baselines."""
import json,runpy,sys
from itertools import product
from pathlib import Path
qs=(5,7,11,13,17,19)
modes=('W73_EXACT','W73_STRONGER','W74_T2')
fields=('q','pool','mode','init','ng','rounds','grp_c1','grp_c2','grp_c3','surv','d0','d1','d2','ch0','ch1','ch2')
def require(c,m):
    if not c:raise ValueError(m)
lines=Path(sys.argv[1]).read_text().splitlines()
require(lines[0]=='CENSUS 3001132' and len(lines)==55,'census line count')
expected_74=runpy.run_path(sys.argv[2])['EXPECTED_50M']
expected_73=json.loads(Path(sys.argv[3]).read_text())['primes_q']
rows={}
for line in lines[1:]:
    toks=line.split()
    require(toks[0]=='RES','bad prefix')
    pairs=[x.split('=',1) for x in toks[1:]]
    require(len(pairs)==len(fields) and {k for k,v in pairs}==set(fields),'field mismatch')
    v=dict(pairs);key=(int(v['q']),v['pool'],v['mode'])
    require(key not in rows,'duplicate row')
    nums={k:int(v[k]) for k in fields[3:]}
    require(all(n>=0 for n in nums.values()),'negative field')
    require(nums['surv']==sum(nums[f'd{d}'] for d in range(3))<=nums['init'] and nums['d2']<=nums['ng']<=nums['init'],'count invariants')
    if key[1]=='A':require(nums['init']==nums['ng'] and nums['d0']==nums['d1']==0,'A depth')
    if key[1]=='B':require(nums['d0']==0,'B depth')
    if key[2]!='W74_T2':require(nums['grp_c3']==0,'wrong T2 removals')
    rows[key]=nums
require(set(rows)==set(product(qs,'ABC',modes)),'bad row key set')
for q,pool in product(qs,'ABC'):
    a,b,c=[rows[q,pool,m] for m in modes]
    require(a['init']==b['init']==c['init'] and a['ng']==b['ng']==c['ng'],'mode input mismatch')
    for k in ['surv','d0','d1','d2','ch0','ch1','ch2']:
        require(a[k]>=b[k]>=c[k],f'nonmonotone modes {q} {pool} {k}')
for key,exp in expected_74.items():
    require(tuple(rows[key][k] for k in ('surv','d0','d1','d2','ch0','ch1','ch2'))==exp,f'W74 expectation mismatch {key}')
for q,pool in product(qs,'BC'):
    orig=expected_73[str(q)]['pool_'+pool.lower()]
    v=rows[q,pool,'W73_EXACT']
    require([v[f'd{d}'] for d in range(3)]==orig['surviving_by_depth'],'W73 baseline counts')
    require([v[f'ch{d}'] for d in range(3)]==orig['charge_floor_1e9_by_depth'],'W73 baseline exact floors')
print('PASS actual 54 exact Cartesian keys, each row schema, count/depth and mode-monotonicity constraints')
print(f'PASS {len(expected_74)}/25 W74 published expectations, explicit tuple comparisons')
print('PASS 12/12 independent W73 B/C baseline rows, all 72 depth counts and exact charge floors')
print('Scope: 29 rows absent from W74 hardcoded expectations; actual live census and structural checks are not independent re-derivations of those rows.')
