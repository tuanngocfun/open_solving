#!/usr/bin/env python3
"""Independent membership audit; no arithmetic certificates inferred."""
import argparse,ast,json
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('--repo',type=Path,required=True)
ap.add_argument('--source',type=Path,required=True)
ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args()
b=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
c=json.loads((b/'wave86/review/cohort_reconciliation.json').read_text())
s=b/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
shards={n:list(map(int,(s/f's{n}_ge100.txt').read_text().split())) for n in (17,18,19)}
population=set(x for v in shards.values() for x in v)
if len(population)!=557 or sum(map(len,shards.values()))!=557 or population!=set(c['population']): raise ValueError('census mismatch')
v={}
for n in ast.parse((a.source/'w89_gate_validator.py').read_text()).body:
 if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id.endswith('_IDS'):
  x=list(ast.literal_eval(n.value))
  if len(x)!=len(set(x)):raise ValueError('duplicate: '+n.targets[0].id)
  v[n.targets[0].id]=set(x)
C=set(c['certified57']);O=set(c['outside_two_screens45'])
P=v['EXPECTED_PRIOR_95_IDS'];N=v['EXPECTED_W89_NEW_118_IDS'];U=v['EXPECTED_CUMULATIVE_213_IDS']
parts=[v[x] for x in ('EXPECTED_CRTB_41_IDS','EXPECTED_Q60_4_IDS','EXPECTED_D1B_25_IDS','EXPECTED_S1_12_IDS','EXPECTED_S2_12_IDS','EXPECTED_S3_12_IDS','EXPECTED_S4_12_IDS')]
if not (len(C)==57 and len(P)==95 and len(N)==118 and len(U)==213 and C<=P and not P&N and P|N==U and U<=population and sum(map(len,parts))==len(N) and set.union(*parts)==N and len(O)==45 and O==parts[0]|parts[1]==v['EXPECTED_OUTSIDE_45_IDS']):raise ValueError('cohort mismatch')
fake=set(range(20000000,20000344))
out={'status':'PASS_MEMBERSHIP_ONLY','population_size':len(population),'shard_counts':{k:len(x) for k,x in shards.items()},'prior_verified_57':sorted(C),'prior_claimed_95':sorted(P),'new_claimed_118':sorted(N),'claimed_213':sorted(U),'claimed_additional_156_not_in_repo57':sorted(U-C),'actual_remaining_if_claimed_213_were_certified':sorted(population-U),'actual_remaining_before_new_independent_certification':sorted(population-C),'placeholder_count':len(fake),'placeholder_in_actual_population':len(fake&population),'placeholder_omits_real_remaining':len((population-U)-fake),'outside45_correct_membership':True,'outside45_verified_cleared_by_identity_alone':False,'candidate_census_paths_exist':[ (b/'wave85/review/census/ge100_public_557.json').exists(), (b/'wave86/review/ge100_public_557.json').exists() ]}
a.out.write_text(json.dumps(out,indent=2)+'\n')
