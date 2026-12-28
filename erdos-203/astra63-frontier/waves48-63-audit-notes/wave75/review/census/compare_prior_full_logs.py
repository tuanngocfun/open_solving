"""Compare W75 all 66 expectations against the earlier W74 independent logs.

The 60 matches are historical cross-evidence, not a new replay.
"""
import runpy,sys
from pathlib import Path

def require(c,m):
    if not c:raise RuntimeError(m)
t08=runpy.run_path(sys.argv[1])
base=Path(sys.argv[2])
expected=t08['EXPECTED_66'];fields=t08['NUM_FIELDS']
known={}
for f in ('mixed_50m.log','any_d2_50m.log'):
    lines=(base/f).read_text().splitlines()
    require(lines[0]=='CENSUS 3001132','unexpected header')
    for line in lines:
        if not line.startswith('RES '):continue
        vals=dict(t.split('=',1) for t in line.split()[1:])
        key=(int(vals['q']),'ALL_D2' if f=='any_d2_50m.log' else vals['pool'],vals['mode'])
        require(key not in known,'duplicate')
        known[key]=tuple(int(vals[k]) for k in fields)
        require(key in expected and known[key]==expected[key],f'nonmatch {key}')
require(len(known)==60,'expected 60 old keys')
new=set(expected)-set(known)
require(new=={(q,'ALL_D2','W74_T2') for q in (5,7,11,13,17,19)},'new key mismatch')
print(f'PASS {len(known)}/66 exact prior log matches ({len(known)*len(fields)} integer fields); six ALL_D2 T2 rows are genuinely new to W75')
for q,_,_ in sorted(new):
    old=dict(zip(fields,expected[(q,'ALL_D2','W73_STRONGER')]))
    newrow=dict(zip(fields,expected[(q,'ALL_D2','W74_T2')]))
    print(q,old['surv'],newrow['surv'],old['ch2'],newrow['ch2'])
