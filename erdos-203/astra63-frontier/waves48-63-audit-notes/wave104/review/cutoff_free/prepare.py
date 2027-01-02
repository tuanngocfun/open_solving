import json, pathlib, csv, collections, hashlib
HERE=pathlib.Path(__file__).resolve().parent
AUD=HERE.parent.parent
heavy={int(r['prime']):int(r['weight']) for r in csv.DictReader(open(AUD/'review/heavy/heavy_weights.tsv'),delimiter='\t')}
f=json.loads((AUD/'source/w104_track1_fixtures.json').read_text())
cases=[(c['L'],c['q_min'],sorted(set(f['pinned_pools'][str(c['L'])]['pool_primes']+c['w101_omitted_primes']))) for c in f['hybrid_cases']]
centers=f['pinned_pools'][str(cases[0][0])]['core_primes']
if any(f['pinned_pools'][str(L)]['core_primes']!=centers for L,_,_ in cases):
 raise ValueError('center mismatch')
primes=sorted(set(centers).union(heavy).union(*(set(P) for L,Q,P in cases)))
points=[2**a*3**b for a in range(40) for b in range(50)]
with open(HERE/'input.txt','w') as out:
 print(len(points),len(primes),len(centers),len(cases),100,file=out)
 print(*[primes.index(p) for p in centers],file=out)
 for L,qmin,P in cases:
  print(L,qmin,len(P),*[primes.index(p) for p in P],file=out)
 for p in primes:
  groups=collections.defaultdict(list)
  for i,x in enumerate(points):groups[x%p].append(i)
  w=max(map(len,groups.values()))
  if p in heavy and w!=heavy[p]:raise ValueError((p,w,heavy[p]))
  if p not in heavy and w!=1:raise ValueError((p,w))
  g=[g for g in groups.values() if len(g)>1 or p in centers]
  g.sort(key=len,reverse=True)
  print(p,int(p<=200000),int(p>500),int(p>1000),w,len(g),file=out)
  for row in g:print(len(row),*row,file=out)
meta={'prime_count':len(primes),'heavy_count':len(heavy),'centers':centers,'cases':[(L,qmin,len(P)) for L,qmin,P in cases],'input_sha256':hashlib.sha256((HERE/'input.txt').read_bytes()).hexdigest(),'point_count':len(points)}
print(json.dumps(meta,indent=2))
