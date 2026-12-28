#!/usr/bin/env python3
"""Synthetic numerical-contract test of the actual unified gate; no mathematical replay."""
import contextlib, importlib.util, io, json, pathlib, sys
from types import SimpleNamespace
from unittest.mock import patch
p=pathlib.Path(sys.argv[1]); module=p/'04_json_gate_and_synthesis/run_w77_unified_gate.py'
s=importlib.util.spec_from_file_location('gate',module); g=importlib.util.module_from_spec(s); s.loader.exec_module(g)
for name,record in [('missing_three_required_fields',{'track':'T01','status':'PASS'}),('failed_checks',{'track':'T01','status':'PASS','errors':[],'skipped':[],'checks':{'exact_identity':False}}),('contradictory_log',{'track':'T01','status':'PASS','errors':[],'skipped':[],'checks':{'exact_identity':True}})]:
    try:
        g.extract_single_json(('FAIL: identity failed\n' if name=='contradictory_log' else '')+json.dumps(record),'T01')
        print('ACTUAL_GATE_ACCEPTS_INVALID',name)
    except (SystemExit,ValueError):
        print('rejected',name)
records={
'T01':dict(open8_live_local_cover=8,open8_total_covers=437,local10_total_covers=245),
'T02':dict(v2zero_w8={'branches_eliminated':20},residuals_45={'factored_complete':41}),
'T03':dict(w512_gp_prime_bounds={'5':1740,'7':2828,'11':5145,'13':6428,'17':8658,'19':9789},m6_repaired_q13_w8={'margin_tightened_vs_old':True}),
'T04':dict(q13_m2_theorem={'exact_min_extra':4},small_geometry_q17_q19={'all_orbits_strict_lb_ge':3}),
'T05':dict(exhaustive_cases_tested=3654,exhaustive_feasible_lt_4=0),
'T06':dict(saving_zero_closed=248,boundary_count=2,all_250_closed=True),
'T07':dict(issue_3='OPEN',direct_public_samples_replayed={'count':3}),
'T08':dict(parser_fixtures={'negative_rejected':12},toy={'rows_matched':66},live_50m={'executed':False}),
'T09':dict(negative_cases_rejected=20,positive_controls_accepted=9)}
calls=[]
def fake(cmd,**kw):
    tag=pathlib.Path(cmd[3]).name.split('_')[1].upper()
    rec=dict(track=tag,status='PASS',**records[tag],checks={'exact_math':False})
    calls.append((tag,cmd))
    return SimpleNamespace(returncode=0,stdout=json.dumps(rec),stderr='synthetic math failed')
out=io.StringIO()
with patch.object(sys,'argv',['gate','--pkg-dir',str(p),'--repo-dir','nonexistent-synthetic-test','--external-preflight-passed','--run-heavy-t02','--run-50m']),patch.object(g.subprocess,'run',fake),contextlib.redirect_stdout(out):
    g.main()
rec=json.loads(out.getvalue().splitlines()[-1])
print('MOCK release label:',rec['gate'],'calls:',len(calls),'accepted check=false, live_50m.executed=false, missing errors/skipped:',True)
print('actual command T08 includes --run-50m:',any(t=='T08' and '--run-50m' in c for t,c in calls))
print('any actual command includes --run-d1-gmp:',any('--run-d1-gmp' in c for _,c in calls))
