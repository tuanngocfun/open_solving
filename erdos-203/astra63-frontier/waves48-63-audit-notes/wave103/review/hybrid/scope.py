import json,sys
from pathlib import Path
from collections import Counter
a=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2]))
P={r['L']:{p for p,v in r['factors']} for r in b['certificates']}
out=[]
for row in a['joint_center_coupled_failed_4_at_200k']:
 L=row['L']; small=set(a['pinned_period_pools'][str(L)]['pool_primes']); complete=P[L]
 if small-complete or set(row['Q_ext_primes'])&complete:raise ValueError('not subset/disjoint')
 omitted=sorted(complete-small)
 w=[max(Counter(pow(2,i,p)*pow(3,j,p)%p for i in range(40) for j in range(50)).values()) for p in omitted]
 item={'L':L,'q_min':row['q_min'],'omitted_primes':omitted,'weights':w,'additive_correction':sum(w),'full_pool_fixed_ext_bound':row['coupled_B_C']+sum(w)}
 if not all(v==1 for v in w) or item['full_pool_fixed_ext_bound']>=2000:raise ValueError('not strict')
 out.append(item)
Path(sys.argv[3]).write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
