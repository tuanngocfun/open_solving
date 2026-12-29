import itertools,json,math,pathlib
p=pathlib.Path(__file__).resolve().parents[1]/'ap'/'two_residue_extension.jsonl'
logs=[json.loads(line) for line in p.read_text().splitlines()]
assert {(r['q'],r['k']) for r in logs}=={(13,4),(17,2),(17,3),(17,4),(19,1),(19,2),(19,3),(19,4)}
for row in logs:
 q=row['q']; k=row['k']
 assert row['configs']==math.comb(2*q-20,2)*(q-1)
 assert 0<=row['covers']<=row['necessary']<=row['configs']
 for e in row['examples']:
  w=e['witness']; Q=q*q
  assert {a%q for a in w['A']}=={a%q for a in range(-5,6)}
  assert {b%q for b in w['B']}=={b%q for b in range(-5,6)}
  C={a%q for a in range(k-9,10-k)}
  D={a%q for a in range(-k,k+1)}
  for f,z in e['pair']:
   (C if f=='C' else D).add(z%q)
  assert {c%q for c in w['C']}==C and len(w['C'])==len(C)
  assert {d%q for d in w['D']}==D and len(w['D'])==len(D)
  assert w['m']==e['t']*q-1
  assert all((a+b)%Q in w['C'] or (a+w['m']*b)%Q in w['D'] for a,b in itertools.product(w['A'],w['B']))
assert sum(r['configs'] for r in logs)==15564
assert sum(r['necessary'] for r in logs)==1102
assert sum(r['covers'] for r in logs)==18
checked=0
for q in (19,23,29,47):
 for r in (1,2,3):
  Q=q**r
  for m in range(q-1,Q,q):
   A=B=set(range(-5,6)); C={x%Q for x in range(-8,11)}
   # independently derive output D from every uncovered pair
   uncovered=[(a,b) for a,b in itertools.product(A,B) if a+b not in range(-8,11)]
   D={(a+m*b)%Q for a,b in uncovered}
   assert len(C)==19 and len(D)==3 and {d%q for d in D}=={0,1,q-1}
   assert all((a+b)%Q in C or (a+m*b)%Q in D for a,b in itertools.product(A,B))
   checked+=1
print(json.dumps(dict(ledger_configs=15564,necessary=1102,full_covers=18,explicit_examples_verified=sum(len(r['examples']) for r in logs),all_depth_slope_checks=checked),indent=2))
