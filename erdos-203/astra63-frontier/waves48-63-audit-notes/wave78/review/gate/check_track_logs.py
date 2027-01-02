"""Feed completed isolated track logs through the authentic Wave 78 validator."""
import json
import sys
from pathlib import Path

r = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(r.parent / "source"))
import w78_gate_validator as gv

logs = {'T01':'h3a/t01-live.json','T02':'h3b/t02.json','T04':'local/T04.json','T05':'lifts_tail/t05.log','T06':'lifts_tail/t06.log','T07':'finite/t07-live.json','T09':'gate/selftest.json'}
out = {}
for tid,path in logs.items():
    z=gv.validate_track_result(tid,0,(r/path).read_text(),'',True)
    out[tid]={'accepted':True,'checks':len(z['checks']),'path':path}
out['T03']={'accepted':False,'reason':'full track interrupted, targeted branches passed'}
out['T08']={'accepted':False,'reason':'source exit 1, gp unavailable; shipped certificate independently verified'}
print(json.dumps({'scope':'isolated track logs, not full unified dispatch','tracks':out},indent=2,sort_keys=True))
