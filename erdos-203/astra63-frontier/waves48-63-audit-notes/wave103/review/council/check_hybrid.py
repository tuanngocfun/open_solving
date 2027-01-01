import json, math, sys
from collections import Counter
from pathlib import Path
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/w103audit')
d=json.loads((root/'input/w103_hybrid_coupled_report.json').read_text())
w=json.loads((root/'review/hybrid/prefix_scope.json').read_text())
pfile=next((root/'repo').rglob('w101_ge100_open397_certificates.json'))
full={r['L']:{p for p,v in r['factors']} for r in json.loads(pfile.read_text())['certificates']}
L=w['L']; P=set(d['pinned_period_pools'][str(L)]['pool_primes']); C=[5,7,11,13]; Q=w['alternative_Q']
def require(b, msg):
 if not b: raise RuntimeError(msg)
def prime(p):return p>=2 and all(p%i for i in range(2,math.isqrt(p)+1))
require(len(set(Q))==len(Q)==w['K'] and all(prime(q) and w['q_min']<q<=200000 and q not in full[L] for q in Q),'invalid external list')
S=[2**i * 3**j for i in range(40) for j in range(50)]
T=[x for x in S if all(x%p!=r for p,r in zip(C,w['center_residues']))]
def wt(p, vals):return max(Counter(x%p for x in vals).values(),default=0)
U=len(S)-len(T); tail=sum(wt(p,T) for p in P-set(C)); ext=sum(wt(q,T) for q in Q)
require(U+tail+ext==2003,'wrong witness')
rows=[]
for case in d['joint_center_coupled_failed_4_at_200k']:
 L=case['L']; P=set(d['pinned_period_pools'][str(L)]['pool_primes']); Q=set(case['Q_ext_primes'])
 require(P<=full[L] and not Q&full[L],'pool inclusion/disjointness')
 missing=full[L]-P
 require(all(wt(q,S)==1 for q in missing),'not singleton')
 # verify max over fixed-specific set (specialist used bitsets)
 b=case['coupled_B_C']+len(missing)
 require(b<2000,'not strict')
 rows.append({'L':L,'q_min':case['q_min'],'omitted':len(missing),'corrected_upper':b})
print(json.dumps({'alternate':{'U':U,'base_residual_sum':tail,'ext_residual_sum':ext,'bound_lower':U+tail+ext},'correction':rows},indent=2))
