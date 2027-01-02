#!/usr/bin/env python3
"""Read-only contract check; no claim of executing heavy tracks."""
import runpy,sys,json
from pathlib import Path
from fractions import Fraction as F

def need(ok,msg):
    if not ok: raise RuntimeError(msg)
root=Path(sys.argv[1]); pkg=Path(sys.argv[2]); b=root/'erdos-203/astra63-frontier/waves48-63-audit-notes'
t08=runpy.run_path(str(pkg/'03_issue3_d1_and_strict_census/w77_t08_census_strict_json.py'))
gate=runpy.run_path(str(pkg/'04_json_gate_and_synthesis/run_w77_unified_gate.py'))
selftest=runpy.run_path(str(pkg/'04_json_gate_and_synthesis/w77_t09_json_gate_selftest.py'))
e74=runpy.run_path(str(b/'wave74/source/02_incidence_peeling_and_escape/verify_w74_incidence_and_escape.py'))['EXPECTED_50M']
e73=json.loads((b/'wave73/review/peeling/mixed_floor_corrections.json').read_text())['primes_q']
out=(b/'wave76/review/census/full_66_raw.log').read_text()
rows=t08['parse_and_verify_output'](out,e74,e73)
need(len(rows)==66,'row count')
print('W77 parser independently reran pinned W76 raw',len(rows),'rows',sum(len(v) for v in rows.values()),'integer fields')
false_live={'parser_fixtures':{'negative_rejected':12},'toy':{'rows_matched':66},'live_50m':{'executed':False}}
gate['_chk_t08'](false_live)
print('FAIL conditional live semantic gate accepted live_50m.executed=False independently of requested full flag')
for track,argv in [('T08',['python','w77_t08_census_strict_json.py','--run-50m']),('T09',['python','w77_t09_json_gate_selftest.py'])]:
    try:selftest['validate_release_command_contract'](track,argv)
    except selftest['GateValidationError'] as ex:print('T09 selftest command contract rejects actual W77 command',track,str(ex))
    else:raise RuntimeError('expected mismatch')
proofs=(F(109019,110520),F(2393351,2433600))
need(proofs[0]-proofs[1]==F(736561,249038400),'bound comparison')
print('worst-overall typo confirmed exact difference',proofs[0]-proofs[1])
