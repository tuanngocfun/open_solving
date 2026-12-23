"""Compare exact independent census, all 21 archived baselines, and stage floor charges."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
Q=[q for q in range(101,200) if all(q%d for d in range(2,isqrt(q)+1))]
def need(c,m):
 if not c:raise RuntimeError(m)
def load(name):
 return {r['q']:r for r in map(json.loads,Path(__file__).with_name(name).read_text().splitlines())}
a,c,p=map(load,('replay.jsonl','census.jsonl','producer_census.jsonl'))
need(set(a)==set(c)==set(p)==set(Q),'incomplete rows')
w=json.loads(Path('w32audit/src/ledger/wave32_tiered_ledger.json').read_text())
need([str(a[q]['saving_combined_floor_S']) for q in Q[:7]]==w['q101_131_discrepancy_resolved']['row_floors_S'],'first seven floors')
s1=s2=st=0
for q in Q:
 need(c[q]==p[q],f'census hash mismatch {q}')
 r=a[q];A,D,C,E,B=map(F,[r[k] for k in ('A','D','C_mix','E_mixed','B')])
 g1=F(q*q,2)*D*r['cross_unit_hi_S'];g2=F(q*q,2)*((A-C)*r['mixed_S']+E*r['mixed_transverse_S']+(A-B)*r['deep_S'])
 need(g1//1==r['saving_D_floor_S'] and g2//1==r['saving_mix_deep_floor_S'] and (g1+g2)//1==r['saving_combined_floor_S'],'floor mismatch')
 need(r['full_M2_hi_S']<=r['no_diag_M2_hi_S'],f'{q} replacement envelope not used')
 s1+=g1//1;s2+=g2//1;st+=(g1+g2)//1
need(st==123752761078808164616,'combined total claimed')
print(json.dumps(dict(stages=len(Q),census_matches=len(Q),survivor_hash_matches=len(Q),separate_D_floors=s1,separate_mix_deep_floors=s2,combined_row_floors=st,rounding_extra=st-s1-s2,scope='local coefficient inequality and canonical W27 30M head-head regeneration only; inherited previous-layer law and correction terms not regenerated'),indent=2))
