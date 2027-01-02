#!/usr/bin/env python3
"""Small exact comparison of threshold pruning against direct all-centre expansion."""
from pathlib import Path
from fractions import Fraction
import json
from project import projection
from strengthen import improve

ledger=json.loads(Path('exact_joint_order_5000.json').read_text())
results=[]
for cap in (12,20,30,40,60,80):
    rows={p:e for p,e in ledger['support'] if e<=cap}
    # all input sets verified via complete ledger; no CRT peel needed for this check.
    if not {5,7,13}<=set(rows): raise ValueError((cap,'missing centres'))
    exhaustive=projection(rows,60,center=(5,7,13))
    branch=improve(rows,60,center=(5,7),extra=13)
    if Fraction(branch['bound'])<Fraction(exhaustive['bound']):raise ValueError((cap,'underbound'))
    if branch['strict'] and not exhaustive['strict']:raise ValueError((cap,'false strict'))
    results.append(dict(cap=cap,exhaustive=exhaustive,branch=branch))
print(json.dumps(dict(status='PASS',cases=results),separators=(',',':')))
