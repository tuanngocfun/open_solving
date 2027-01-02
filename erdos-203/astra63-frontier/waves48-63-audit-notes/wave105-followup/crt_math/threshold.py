from pathlib import Path
import json
from independent import peel,project
J=json.load(open(Path(__file__).parent/'ledger_2000.json'))
lo,hi=1100,2000
records=[]
while lo+1<hi:
    M=(lo+hi)//2;rem,steps=peel([tuple(x) for x in J['support'] if x[1]<=M])
    r=project(rem,60);r['cap']=M;r['residual']=len(rem);records.append(r);print(r,flush=True)
    if r['strict']:lo=M
    else:hi=M
    Path('threshold.json').write_text(json.dumps(dict(last_strict_observed=lo,first_non_strict_observed=hi,records=records),indent=2)+'\n')
print('bracket',lo,hi)
