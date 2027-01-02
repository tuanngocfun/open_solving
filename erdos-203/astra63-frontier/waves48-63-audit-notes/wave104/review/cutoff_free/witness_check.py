import json,csv,pathlib,collections
HERE=pathlib.Path(__file__).resolve().parent
AUD=HERE.parent.parent
heavy={int(r['prime']):int(r['weight']) for r in csv.DictReader(open(AUD/'review/heavy/heavy_weights.tsv'),delimiter='\t')}
f=json.loads((AUD/'source/w104_track1_fixtures.json').read_text())
results=json.loads((HERE/'results.json').read_text())
points=[2**a*3**b for a in range(40) for b in range(50)]
def w(prime,T):return max(collections.Counter(x%prime for x in T).values(),default=0)
out=[]
for r,c in zip(results['rows'],[x for x in f['hybrid_cases'] for _ in range(2)]):
 C=f['pinned_pools'][str(c['L'])]['core_primes']; P=set(f['pinned_pools'][str(c['L'])]['pool_primes']+c['w101_omitted_primes'])
 H=[p for p in heavy if p>r['q_min'] and p not in P and (r['q_cap']=='all' or p<=200000)]
 center_g=[]
 for p in C:
  groups=collections.Counter(x%p for x in points)
  center_g.append(sorted(groups,key=lambda r:-groups[r]))
 for key in ['at','first_fail']:
  rr=r[key]; center=[center_g[i][j] if j>=0 else 0 for i,j in enumerate(rr['center_group_indices'])]
  T=[x for x in points if all(x%p!=a for p,a in zip(C,center))]
  base= sum(w(p,T) for p in P-set(C))
  rank=sorted(((w(p,T)-1,p) for p in H),key=lambda z:(-z[0],z[1]))
  ext=rr['K']+sum(v for v,p in rank[:rr['K']]) if T else 0
  B=2000-len(T)+base+ext
  if B!=rr['B'] or rr['parts']!=[2000-len(T),base,ext]:raise ValueError((r['L'],r['q_min'],key,B,rr))
  out.append({'L':r['L'],'q_min':r['q_min'],'q_cap':r['q_cap'],'kind':key,'candidate_heavy_count':len(H),'K':rr['K'],'B':B,'residues':center,'parts':rr['parts'],'top_heavy_primes':[p for v,p in rank[:rr['K']]],'heavy_over_200k_selected':[p for v,p in rank[:rr['K']] if p>200000]})
(HERE/'witnesses.json').write_text(json.dumps(out,indent=2)+'\n')
print(len(out),'attaining witnesses exact direct residue recomputation PASS')
