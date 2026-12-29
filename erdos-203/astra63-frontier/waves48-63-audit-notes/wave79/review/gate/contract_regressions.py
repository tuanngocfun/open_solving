"""Local consistency review of mathematical report validation, not an execution test."""
import json
import pathlib
import subprocess
import sys
from unittest.mock import patch
from tempfile import TemporaryDirectory
from zipfile import ZipFile

src = pathlib.Path(__file__).resolve().parents[2] / 'source'
sys.path.insert(0, str(src))
import w79_gate_validator as gv
import run_w79_unified_gate as runner
import external_preflight_w79 as preflight

def nominal(t):
    c=gv.TRACK_CONTRACTS[t]
    return dict(track=t,status='PASS',skipped=[],errors=[],checks={k:True for k in c['required_checks']},
        **{k:v[0] for k,v in c['int_floors'].items()},**c['exact_bools'])

def adapter(t, rec):
    spec=next(s for s in runner.TRACK_SPECS if s[0]==t)
    p=subprocess.CompletedProcess([],0,json.dumps(rec),'')
    with patch.object(runner.subprocess,'run',return_value=p):
        return runner._run_one_track(src,{},*spec)[2]

def trial(name,f):
    try:
        v=f()
    except (gv.GateValidationError,RuntimeError,ValueError) as e:
        return {'case':name,'accepted':False,'reason':str(e)}
    return {'case':name,'accepted':True,'output':v}

def outer_failure():
    # Empty temporary archive, mock only the report-returning subprocess.
    with TemporaryDirectory() as t:
        z=pathlib.Path(t)/'fixture.zip'
        with ZipFile(z,'w'): pass
        p=subprocess.CompletedProcess([],0,json.dumps({'status':'FAIL','executed_tracks':[],'errors':['fixture failure']}),'')
        with patch.object(preflight.subprocess,'run',return_value=p):
            return preflight.dispatch_unified_gate(z,t)

r=nominal('T06'); r['periods_closed']=0
n=nominal('T02'); n['totals']={'mod289_strict_consistent':224,'mod289_disjunctive_fixed_proj_feasible':224}
o=nominal('T04'); o['q17_q19_exact_no_drop_proved']=0; o['q17_q19_strict_drops']=0
p=nominal('T07'); p['factored_partial']=45; p['bpsw_only_gt64']=11
s=nominal('T08'); s['neg_tests_rejected']=45; s['neg_tests_total']=54; s['positive_controls_accepted']=0
results=[trial('T06 rejects zero completed count',lambda:adapter('T06',r)),
         trial('T02 inconsistent summary contradicts mathematical outcome',lambda:adapter('T02',n)),
         trial('T04 reported classification omits all strict drops and no-drop proofs',lambda:adapter('T04',o)),
         trial('T07 reported residuals partial and over64 primes uncertified',lambda:adapter('T07',p)),
         trial('T08 reported negative and positive control totals inconsistent',lambda:adapter('T08',s)),
         trial('outer preflight fails to reject failure summary',outer_failure)]
print(json.dumps({'scope':'local synthetic summary consistency tests only','results':results},indent=2,sort_keys=True))
