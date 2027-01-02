from pathlib import Path
import collections,json
here=Path(__file__).parent
rows=collections.defaultdict(list)
lines=(here/'scan.log').read_text().splitlines()
if lines[0]!='states 5005':raise ValueError('missing states')
for line in lines[1:]:
 j,M,B,*ph=map(int,line.split());rows[j].append((M,B,ph))
ledger=json.loads((here.parent/'k_order/exact_joint_order.json').read_text())
ps=dict(ledger['support']);bs={}
for line in (here/'basepool_prior.txt').read_text().splitlines():
 L,n,*p=map(int,line.split());bs[L]=set(p)
out=[]
for j,(L,q) in enumerate(((10004400,1000),(10208880,1000),(10462320,500),(10462320,1000))):
 seq=rows[j]
 if [x[0] for x in seq]!=list(range(1101)) or any(x[1]>y[1] for x,y in zip(seq,seq[1:])):raise ValueError('invalid scan')
 c=next((x for x in seq if x[1]>=2000),None)
 safe=seq[c[0]-1] if c else seq[-1]
 ext=lambda M:sorted([p for p,e in ps.items() if p>q and p not in bs[L] and e<=M])
 baseline=ledger['cases'][j]['last_safe_cap']; safeM,safeB,safePhase=safe
 out.append({'L':L,'strict_qmin':q,'last_strict_M_in_census':safeM,'scope':'EXACT_FINITE_FAN_EXCLUSION','first_crossing_M':c[0] if c else None,'B_last_strict':safeB,'phase_last_strict':safePhase,'B_first_crossing':c[1] if c else None,'B_cap1100':seq[-1][1],'B_previous_K_only_cap':seq[baseline][1],'previous_K_only_cap':baseline,'base_count':len(bs[L]),'external_count_last_strict':len(ext(safeM)),'external_count_cap1100':len(ext(1100)),'new_primes_at_crossing':sorted(set(ext(c[0]))-set(ext(safeM))) if c else None})
print(json.dumps({'center_states':5005,'n':2000,'order_cap':1100,'cases':out},indent=2))
