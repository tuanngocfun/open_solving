import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'source'))
from w78_t03_m2_repaired_and_m_neg1_lift import enumerate_key_repaired,verify_m_neg1_family_and_lifts
base=Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
ledger=json.loads((base/'wave76/review/rank/m2-support-ledger.json').read_text())
keys=[e for e in ledger['keys'] if e['status'] in ('LOCAL_COVER','HOLD_HIGHER_NULLITY','KNOWN_LOCAL_COVER_HIGHER_NULLITY')]
if len(keys)!=22:raise ValueError('wrong key count')
rows=[]
for r in keys:
 t,q,m=tuple(r['shape']),r['q'],r['m']
 z=enumerate_key_repaired(t,q,m,True)
 if z['zero_weight2_covers']!=0 or z['normalized_covers']!=0:raise ValueError(z)
 rows.append(z)
f,l=verify_m_neg1_family_and_lifts()
print(json.dumps({'zero_only':rows,'ap':f,'lifts':l},sort_keys=True))
