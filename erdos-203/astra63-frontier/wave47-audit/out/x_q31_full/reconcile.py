import json,itertools as I
from pathlib import Path
import full31 as F
p=Path(__file__).resolve().parent
old=json.loads((p.parent/'x_q31/census.json').read_text())
prior=json.loads((p.parent/'x_q31/moment31_results.json').read_text())
new=json.loads((p/'full31_results.json').read_text())
cycles=json.loads((p/'cycle_witnesses.json').read_text())
moment_w=json.loads((p/'new_witnesses.json').read_text())
Q=31
def req(c,s):
    if not c:raise ValueError(s)
C=set(map(tuple,old['H_blind']));P=set(map(tuple,old['parity']))
oldR={tuple(x['canon']):x['status'] for x in prior};newR={tuple(x['canon']):x['status'] for x in new}
req(len(oldR)==175 and len(newR)==len(new),'status duplicate')
req(not(set(oldR)&set(newR) or P&set(newR)),'overlap')
cover=set()
for w in moment_w+cycles:
    can=tuple(w['canon']);m=w.get('m',can[-1])
    S=list(map(set,(w['A_c'],w['B_c'],w['C'],w['D'])))
    req(sum(map(len,S))==60,'bad line count')
    req(all(all(0<=x<Q for x in T) for T in S),'offset outside')
    req(F.canon(tuple(map(len,S))+(m,))==can,'wrong canonical')
    a,b,c,d=S
    req(all(x in a or y in b or (x+y)%Q in c or (x+m*y)%Q in d for x,y in I.product(range(Q),repeat=2)),'uncovered')
    cover.add(can)
live={t for t,s in newR.items() if s=='LIVE'};elim={t for t,s in newR.items() if s=='ELIM'}
req(live<=cover,'missing moment witness')
req(not cover&elim,'contradiction')
universe=C-P-set(oldR)
req(set(newR)<=universe and cover<=universe,'new outside')
remaining=universe-cover-elim
full_elim=elim|{t for t,s in oldR.items() if s=='ELIM'}
full_cover=cover|P|{t for t,s in oldR.items() if s=='LIVE'}
req(not full_elim&full_cover,'full overlap')
req(full_elim|full_cover|remaining==C,'incomplete accounting')
summary={'H_blind':len(C),'prior_parity':len(P),'prior_moment_elim':sum(s=='ELIM' for s in oldR.values()),'prior_moment_cover':sum(s=='LIVE' for s in oldR.values()),'attempted_new':len(newR),'moment_elim':len(elim),'moment_cover':len(live),'moment_timeout':sum(s=='TIMEOUT' for s in newR.values()),'moment_not_run':len(universe-set(newR)), 'distinct_cycle_witnesses':len(cycles),'new_cover_union':len(cover),'unresolved':len(remaining),'full_elim':len(full_elim),'full_cover':len(full_cover),'remaining':sorted(remaining)}
(p/'summary.json').write_text(json.dumps(summary,indent=2))
print(summary)
