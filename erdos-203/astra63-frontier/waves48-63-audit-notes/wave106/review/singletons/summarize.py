import re,json
from pathlib import Path
files=['fast.log','ext.log']
s=''.join(Path(x).read_text() for x in files)
rows=re.findall(r'^q=(\d+) norm=(\d+) orbits(?:_checked)?=(\d+) (?:deficit_norm|def)=(\d+) slopes=\[(.*?)\]',s,re.M)
expected=json.loads(Path('oracle.json').read_text())['singleton_closure_q_le199']
expected_rows={}
for q,a,b,m,k,cl in expected:
    expected_rows.setdefault(q,{}).setdefault(m,set()).add((a,b))
if len(rows)!=44 or len(expected_rows)!=44:raise ValueError('rowcount')
for q,n,orb,d,sl in rows:
    q,n,orb,d=map(int,(q,n,orb,d))
    expected_slopes={m:len(ab) for m,ab in expected_rows[q].items()}
    got_slopes={int(m):int(k) for m,k in re.findall(r'(\d+):(\d+)',sl)}
    if got_slopes!=expected_slopes or d!=sum(expected_slopes.values()) or n!=(q-1)*(q-2)**2//2:raise ValueError((q,n,orb,d,sl,expected_slopes))
out={'primes':len(rows),'normalized_graphs':sum(int(r[1]) for r in rows),'orbits':sum(int(r[2]) for r in rows),'deficits':sum(int(r[3]) for r in rows),'all_deficit_counts_match_explicit_AP_oracle':True}
print(out)
Path('replay_summary.json').write_text(json.dumps(out,indent=2)+'\n')
