import collections,json, pathlib, hashlib,itertools
p=pathlib.Path(__file__).resolve().parent/'repo/erdos-203/astra63-frontier/waves48-63-audit-notes/wave105/review/h3all/all48.json'
data=json.loads(p.read_text()); rows=data['rows']
report={'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'rows':len(rows),'alpha_counts':dict(collections.Counter(r['alpha'] for r in rows)),'beta_counts':dict(collections.Counter(r['beta'] for r in rows)),'balanced_rows':sum(r['c']==r['d'] for r in rows),'sharp_rows':sum(r['c']+r['d']==r['alpha']+r['beta']-2 for r in rows),'roots':sum(r['roots_tested'] for r in rows),'live_branches':sum(len(r['live_branches']) for r in rows),'a3_rows':sum(r['alpha']==3 for r in rows),'a3_live':sum(len(r['live_branches']) for r in rows if r['alpha']==3),'w7_w8':data['w7_w8_verifications']}
# Independent exact finite cover check (only rows with b=q-2).
# affine changes normalize holes of B to 0 and 1; independent translation of A permits 0∈A.
# For each A and C, compute required D as union of right neighbors of u outside C.
def check(a,b,c,d,q,m):
 if b!=q-2: raise ValueError('requires two holes')
 n=0;positive=0;first=None;min_d=q
 for others in itertools.combinations(range(1,q),a-1):
  A=(0,)+others
  adj=[0]*q
  for x in A:
   for y in range(2,q):
    adj[(x+y)%q]|=1<<((x+m*y)%q)
  for excluded in itertools.combinations(range(q),q-c):
   req=0
   for u in excluded:req|=adj[u]
   dc=req.bit_count(); min_d=min(min_d,dc);n+=1
   if dc<=d:
    positive+=1
    if first is None:
     first={'A':A,'B':list(range(2,q)),'C':sorted(set(range(q))-set(excluded)),'D':[i for i in range(q) if req>>i&1]}
 return {'a':a,'b':b,'c':c,'d':d,'q':q,'m':m,'cases':n,'positive':positive,'min_required_d':min_d,'first_cover':first}
report['actual_grid_probes']=[check(4,11,7,6,13,2), check(11,11,10,10,13,3), check(11,11,10,10,13,9)]
print(json.dumps(report,indent=2,sort_keys=True))
