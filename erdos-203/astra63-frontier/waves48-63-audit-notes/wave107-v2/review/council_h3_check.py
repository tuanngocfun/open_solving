from pathlib import Path
from collections import Counter
import json, hashlib
path=Path('/tmp/w107v2/input/track1_h3_all48/all48.json')
expected='e6016e5f724cd3ed447c5386182fb8dc9942ed7a5bdf701c7155c54bde9bb8fb'
def require(x,msg):
    if not x: raise ValueError(msg)
require(hashlib.sha256(path.read_bytes()).hexdigest()==expected,'ledger hash mismatch')
rows=json.loads(path.read_text())['rows']
rmap={r['row_index']:r for r in rows}
require(len(rows)==len(rmap)==48,'rows')
roots=sum(r['roots_tested'] for r in rows)
live=[(r['row_index'],b['q'],b['m'],tuple(r['tuple'])) for r in rows for b in r['live_branches']]
require(roots==511 and len(live)==len({t[:3] for t in live})==218,'root/live counts')
pos={(4,13,2),(13,17,9),(24,17,9),(26,19,10),(39,19,10)}
neg={(48,13,3),(48,13,9),(12,11,3),(18,11,4),(18,11,6),(23,13,3),(23,13,11),(30,13,11),(34,17,9),(42,17,4),(42,17,13)}
counts=Counter()
for i,q,m,sizes in live:
    k=(i,q,m)
    require(m%q not in (0,1),'invalid slope')
    if any(s>q for s in sizes): tag='oversize'
    elif q in sizes[2:]: tag='full diagonal'
    elif k in pos: tag='explicit positive'
    elif k in neg: tag='explicit negative'
    else: tag='unclassified'
    counts[tag]+=1
require(counts=={'oversize':59,'full diagonal':12,'explicit positive':5,'explicit negative':11,'unclassified':131},str(counts))
print('ledger',len(rows),roots,len(live),dict(sorted(counts.items())))
# Two explicit fixed witnesses reproduced pointwise independently from witness output.
witnesses=[
(13,17,9, set(range(6)),{0,1,2,3,4,6,8,10,12,14,16},set(range(9)),set(range(5,11))),
(39,19,10,set(range(10)),set(range(11)),{0,*range(5,15)},{1,2,3,4,10,11,12,13})]
for i,q,m,A,B,C,D in witnesses:
    sizes=tuple(rmap[i]['tuple'])
    require(tuple(map(len,(A,B,C,D)))==sizes,'witness sizes')
    require(all(0<=k<q for S in (A,B,C,D) for k in S),'coordinate range')
    pts={(x,y) for x in A for y in B}
    anti={(x,y) for x,y in pts if (x+y)%q not in C and (x+m*y)%q not in D}
    require(not anti,'not a cover')
    print('positive',i,q,m,'all points',len(pts),'uncovered',len(anti))
# Analytic lower bound for missing singleton C from inclusion-exclusion and injectivity.
for i,q,m in sorted(neg-{(48,13,3),(48,13,9)}):
    a,b,c,d=rmap[i]['tuple']
    require(c==q-1 and m%q!=1 and a+b-q>d,'singleton bound fails')
    print('negative',i,q,m,'D>=',a+b-q,'>',d)
