"""Independent council ledger comparison and reciprocal witness check."""
import json
from itertools import product
from math import prod
from pathlib import Path
import sys
p=Path(sys.argv[1])
f=lambda filename:json.loads(filename.read_text())
a=f(p/'input/w103_h3_all48_ledger.json')
b=f(p/'review/h3/replayed_BO.json')
c=f(p/'review/h3/replayed_pinned_BO.json')
out={}
for label,x in [('stock',b),('support_pinned',c)]:
    if len(x['rows'])!=48 or [r['row_index'] for r in x['rows']]!=list(range(1,49)):raise ValueError('row IDs')
    out[label]={'mismatched_rows':[r['row_index'] for r,s in zip(a['rows'],x['rows']) if r!=s],
        'roots':sum(r['roots_tested'] for r in x['rows']),
        'live':sum(r['live_count'] for r in x['rows']),
        'unfactored':sum(r['unfactored_count'] for r in x['rows']),
        'closed':x['summary']['closed_by_all_minors'],
        'p0_equal':a['p0_regressions']==x['p0_regressions'],
        'w78_equal':a['w7_w8_verifications']==x['w7_w8_verifications']}
q=13
A=(1,2,11,12);B=tuple(x for x in range(q) if x not in (6,7));C=(0,1,2,6,7,11,12);D=(4,5,6,7,8,9)
# direct Lagrange complete-homogeneous moments, not truncated ordinary coefficients.
A6=sum(pow(x,len(A)-1+6,q)*pow(prod((x-y)%q for y in A if y!=x),-1,q) for x in A)%q
out['witness']={'q':q,'m':2,'covered':sum((x+y)%q in C or (x+2*y)%q in D for x,y in product(A,B)),'total':len(A)*len(B),'A6':A6,'active_A6':len(A)>=6}
if out['stock']['mismatched_rows']!=[32] or out['support_pinned']['mismatched_rows'] or out['witness']!={'q':13,'m':2,'covered':44,'total':44,'A6':7,'active_A6':False}:raise ValueError(out)
print(json.dumps(out,indent=2))
