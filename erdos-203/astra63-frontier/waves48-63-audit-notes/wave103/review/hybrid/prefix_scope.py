import json,sys,math
from collections import Counter
from pathlib import Path
d=json.load(open(sys.argv[1])); res=json.load(open(sys.argv[2]))[0]
row=d['joint_center_coupled_failed_4_at_200k'][0]; L=row['L']; P=set(d['pinned_period_pools'][str(L)]['pool_primes']); C=[5,7,11,13]; rr=res['prefix_bound']['max_terms'][2]; K=res['prefix_max_K']
grid=[(2**i,3**j) for i in range(40) for j in range(50)]
outside=[(a,b) for a,b in grid if not any(a*b%p==r for p,r in zip(C,rr))]
def wt(p,S):return max(Counter(a*b%p for a,b in S).values())
pr=bytearray(b'\1')*200001;pr[:2]=b'\0\0'
for p in range(2,math.isqrt(200000)+1):
 if pr[p]:pr[p*p::p]=b'\0'*((200000-p*p)//p+1)
cands=[p for p in range(row['q_min']+1,200001) if pr[p] and p not in P]; ws=[(wt(p,grid),wt(p,outside),p) for p in cands]
prefix=sorted(ws,key=lambda t:(-t[0],t[2]))[:K]; best=sorted(ws,key=lambda t:(-t[1],t[2]))[:K]
a=sum(x[1] for x in prefix);b=sum(x[1] for x in best); v=res['prefix_bound']['B']+b-a
o={'L':L,'q_min':row['q_min'],'K':K,'center_residues':rr,'prefix_B':res['prefix_bound']['B'],'prefix_residual_sum':a,'alternative_residual_sum':b,'alternative_B_lower_bound':v,'alternative_Q':[x[2] for x in best]}
Path(sys.argv[3]).write_text(json.dumps(o,indent=2)+'\n'); print(json.dumps(o),flush=True)
