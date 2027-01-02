#!/usr/bin/env python3
"""Mock subprocess outcomes to test mathematical result acceptance, not to rerun the math."""
import contextlib, importlib.util, io, json, pathlib, sys
from unittest.mock import patch
from types import SimpleNamespace
p=pathlib.Path(sys.argv[1]); spec=importlib.util.spec_from_file_location('gate',p/'05_external_preflight_gate_and_synthesis/run_w76_unified_gate.py'); g=importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
# A synthetic diagnostic, not a certificate. All positive strings plus an explicit failed result.
bad='FAIL mathematical identity: W6_ELIM false; W6_SURV false; 35837 ELIMINATED NOT VERIFIED; 41 M1_CONTENT_ALL61; 511 819 1495 2132 2686 3018; CE-A CE-B; 552 384; 465312669/38795680 OPEN; PASS: W76_T08_ISSUE3_PROVENANCE_AUDIT ISSUE_3_STILL_OPEN; 12/12 60/66 PASS_LIVE_50M: 66/66 PASS_TOY_5000 2430117871 1241318560'
for mode in ('--release','--fast-skip-50m'):
 calls=[]
 def fake(cmd,**kw):
  calls.append(cmd);return SimpleNamespace(returncode=0,stdout=bad,stderr='FAIL')
 out=io.StringIO()
 with patch.object(sys,'argv',['gate','--pkg-dir',str(p),'--repo-dir','nonexistent-synthetic-test','--external-preflight-passed',mode]),patch.object(g.subprocess,'run',fake),contextlib.redirect_stdout(out):
  g.main()
 result=json.loads(out.getvalue().splitlines()[-1]); print(mode,'MOCK calls',len(calls),'label',result['gate'],'skipped',result['skipped'],'accepted explicit failed synthetic result',True)
 print('T08 command includes --run-d1-gmp:',any('--run-d1-gmp' in c for c in calls));print('T09 command includes --run-50m:',any('--run-50m' in c for c in calls))
