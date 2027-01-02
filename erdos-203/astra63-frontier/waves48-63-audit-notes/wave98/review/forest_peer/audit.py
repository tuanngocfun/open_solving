#!/usr/bin/env python3
"""Independent mathematical forest overlap arithmetic; no incoming edits."""
import sys, json, math, itertools
sys.path.insert(0,sys.argv[1])
import w98_forest_overlap_dp as stock
import w98_compact_amo_binder as binder
L=36
points=[(6,12),(11,23),(11,27),(12,10),(18,5),(22,3),(24,15),(25,6),(32,27)]
g=math.gcd(2**L-1,3**L-1)
factors=[]
n=g
for p in range(2,math.isqrt(n)+1):
 if n%p==0:
  factors.append(p)
  while n%p==0:n//=p
 if n==1:break
if n>1:factors.append(n)
bins={p:{"EMPTY":frozenset()} for p in factors}
for p in factors:
 for i,(a,b) in enumerate(points):
  r=str((-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p)
  bins[p][r]=bins[p].get(r,frozenset())|{i}
h={p:max(map(len,bins[p].values())) for p in factors}
H=sum(h.values()); edge=(5,7)
# For one edge, independent component minimization reduces to pair enumeration.
pair_min=min(h[5]-len(s)+h[7]-len(t)+len(s&t) for s,t in itertools.product(bins[5].values(),bins[7].values()))
# Isolated vertices have zero minimum penalty.
max_union=0; min_cost=H; count=0
for xs in itertools.product(*(bins[p].values() for p in factors)):
 count+=1
 penalty=H-sum(map(len,xs))+len(xs[factors.index(5)]&xs[factors.index(7)])
 min_cost=min(min_cost,penalty); max_union=max(max_union,len(set.union(set(),*xs)))
cert=stock.build_forest_overlap_certificate(L,points,[edge])
witness={int(p):bins[int(p)][r] for p,r in cert['witness'].items()}
wcost=H-sum(map(len,witness.values()))+len(witness[5]&witness[7])
expected={"n":len(points),"H":H,"budget":H-len(points),"min_cost":min_cost,"union_upper_bound":H-min_cost,"strict_unsat":min_cost>H-len(points),"status":"UNSAT_CERTIFIED" if min_cost>H-len(points) else "INCONCLUSIVE"}
if any(cert[k]!=v for k,v in expected.items()) or wcost!=min_cost or min_cost!=pair_min:
 raise SystemExit("independent discrepancy")
# Independent per-vertex table for single edge with canonical root p5.
table={str(p):{r:h[p]-len(s) for r,s in bins[p].items()} for p in factors}
for r,s in bins[5].items():
 table["5"][r]+=min(len(s&t)+h[7]-len(t) for t in bins[7].values())
if table!=cert['dp_table']:raise SystemExit("DP table discrepancy")
print(json.dumps({"gcd":g,"prime_factors":factors,"domain_sizes":{p:len(v) for p,v in bins.items()},"h":h,"brute_assignments":count,"max_union":max_union,"pair_min":pair_min,"witness_cost":wcost,"dp_table_exact_match":True,"computed_summary":expected,"stock_verifier":stock.verify_forest_overlap_certificate(cert)},indent=2,sort_keys=True))
