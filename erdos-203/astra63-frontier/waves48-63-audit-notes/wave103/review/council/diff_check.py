import json, math, itertools, collections, pathlib, sys
r=pathlib.Path(sys.argv[1]); f=json.loads((r/'factorizations.json').read_text()); proofs=json.loads((r/'prime_proofs.json').read_text())
ok={2}; pending=set(map(int,proofs))
for p in sorted(pending):
 d=proofs[str(p)]; fs={int(q):e for q,e in d['factors'].items()}; a=d['witness']
 if not (all(q in ok and type(e) is int and e>=1 for q,e in fs.items()) and math.prod(q**e for q,e in fs.items())==p-1 and 1<a<p and pow(a,p-1,p)==1 and all(math.gcd(pow(a,(p-1)//q,p)-1,p)==1 for q in fs)):
  raise ValueError(('proof',p))
 ok.add(p)
for n,fs in f.items():
 if math.prod(int(p)**e for p,e in fs.items())!=int(n) or not all(int(p) in ok and type(e) is int and e>=1 for p,e in fs.items()):raise ValueError(('factor',n))
def stripped(v):
 for p in (2,3):
  while v%p==0:v//=p
 return v
def stats(points):
 ds={max((a-c,b-d),(c-a,d-b)) for (a,b),(c,d) in itertools.combinations(points,2)}
 hits=collections.Counter(p for a,b in ds for p in f[str(stripped(abs(2**max(a,0)*3**max(b,0)-2**max(-a,0)*3**max(-b,0))))])
 vals=[2**a*3**b for a,b in points]
 ws={int(p):max(collections.Counter(x%int(p) for x in vals).values()) for p in hits}
 if any(hits[str(p)]<2 for p,w in ws.items() if w>=3):raise ValueError('triple hit')
 return {'points':len(points),'classes':len(ds),'heavy':len(ws),'tail_excess_gt1m':sum(w-1 for p,w in ws.items() if p>1000000)}
square=stats(list(itertools.product(range(31),repeat=2))); prefix=stats([(i//31,i%31) for i in range(900)])
# exact log floor sample all values at predeclared cutoffs, alternate binary search via exponentiation
checks=0
for n in map(int,f):
 for q in (50000,200000,1000000):
  i=0
  while q**(i+1)<=n:i+=1
  j=0;m=n
  while m>=q:m//=q;j+=1
  if i!=j: raise ValueError('floor')
  checks+=1
print(json.dumps({'certs':len(ok)-1,'factorizations':len(f),'square':square,'prefix':prefix,'log_floor_checks':checks},indent=2))
