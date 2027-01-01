import json, pathlib, itertools
fx=json.load(open('../../source/w104_track1_fixtures.json'))
c=fx['codex_50_counterexample']; P=fx['pinned_pools'][str(c['L'])]['pool_primes']; C=fx['pinned_pools'][str(c['L'])]['core_primes']; Q=c['alternative_Q']
S=[2**i*3**j for i in range(40) for j in range(50)]
def f(p,x):
 d={}
 for a in x:d[a%p]=d.get(a%p,0)+1
 return max(d.values(),default=0)
outside=[a for a in S if all(a%p!=r for p,r in zip(C,c['center_residues']))]
Qok=len(set(Q))==50 and not set(Q)&set(P)
base=len(S)-len(outside)+sum(f(p,outside) for p in P if p not in C)
ext=sum(f(p,outside) for p in Q)
o={'L':c['L'],'U':len(S)-len(outside),'base':base,'ext':ext,'bound_at_center':base+ext,'Q_distinct_disjoint':Qok}
pathlib.Path('counterexample.json').write_text(json.dumps(o,indent=2)+'\n')
print(o)
