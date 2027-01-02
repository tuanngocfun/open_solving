from pathlib import Path
import json,sys
w102,w100,w101,weights,out=map(Path,sys.argv[1:])
data=json.loads(w102.read_text())['periods']
pools={int(L):[x[0] for x in row['factors']] for L,row in json.loads(w100.read_text())['factors'].items()}
pools.update({row['L']:[x['p'] if isinstance(x,dict) else x[0] for x in row['factors']] for row in json.loads(w101.read_text())['certificates']})
w={int(p):int(n) for p,n in (line.split() for line in weights.read_text().splitlines())}
res=[]
for row in data:
 L=row['L']
 P=pools[L] if row['exact_completely_factored'] else [x for x in pools[L] if x<=200000 or x==row['pool_primes_max']]
 for s,claimed in row['out_of_pool_K_max'].items():
  ranked=sorted([(a,-q) for q,a in w.items() if q not in P and q>int(s)],reverse=True)
  t=0;k=0;gap=row['fan_result']['gap']
  for a,q in ranked:
   if t+a>=gap:break
   t+=a;k+=1
  chosen=[-q for a,q in ranked[:k]]; top=[{'q':-q,'w_q_S':a} for a,q in ranked[:5]]
  claimed_k=claimed['K_max_worst_case_actual']; claimed_worst=sum(a for a,q in ranked[:claimed_k]); claimed_q=[-q for a,q in ranked[:claimed_k]]
  got=dict(claimed_K_actual_sum=claimed_worst,claimed_K_actual_q=claimed_q,strict_budget_holds=claimed_worst<gap,gap=gap,L=L,threshold=s,K=k,sum=t,claimed_K=claimed['K_max_worst_case_actual'],claimed_sum=claimed['sum_w_at_K_max'],top5_match=top==claimed['top5_heaviest_out_of_pool'],chosen=chosen,sample_prefix_match=claimed['verification'] is None or chosen[:10]==claimed['verification']['q_ext_sample'])
  print({key:value for key,value in got.items() if key not in ('chosen','claimed_K_actual_q')});res.append(got)
out.write_text(json.dumps({'sieve_cap':max(w),'rows':res},indent=2))
