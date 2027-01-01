import json,copy,sys,pathlib
pkg=pathlib.Path(sys.argv[1]);sys.path.insert(0,str(pkg))
import w101_redteam_48_design as r
import w101_provenance_manifest_v5 as m
join=pkg/'ge100_join_reference.json'
r.W101_JOIN_PATH=join
cohort=r.load_open_cohort()
stock=r.run_suite()
results={'real_join_mutations':stock,'manifest_membership':{},'semantic_controls':{}}
cand=sorted(cohort['remaining_397'])
for label,values in [('empty',[]),('one_member',[cand[0]]),('all_members',cand),('duplicate',[cand[0],cand[0]]),('prior_closed',[min(cohort['finite_union'])])]:
 try:
  man=m.build_manifest_v5(values,join_json_path=join)
  results['manifest_membership'][label]={'accepted':True,'sha256':man['manifest_sha256']}
 except m.ManifestValidationError as e:results['manifest_membership'][label]={'accepted':False,'error':str(e)}
base=r.build_valid_baseline(cohort)
def probe(name,func):
 try:func();results['semantic_controls'][name]={'accepted':True}
 except Exception as e:results['semantic_controls'][name]={'accepted':False,'error':str(e)}
probe('stock_baseline_full_bundle',lambda:r.verify_bundle(base,cohort))
x=copy.deepcopy(base);x['claim_type']='other';probe('noncandidate_bundle_with_unrelated_fan_period',lambda:r.verify_bundle(x,cohort))
x=copy.deepcopy(base);x['fan_cert']={'status':'STRICT_UNSAT','L':base['L'],'n':1,'H':0,'B_C':0,'min_cost':0};probe('fabricated_fan_arithmetic_only',lambda:r.verify_fan_bound_strict(x))
x=copy.deepcopy(base);x['lineage_chain'][0]['commit_sha']='f'*40;x['lineage_chain'][1]['prev_commit']='f'*40;probe('synthetic_ancestor_relinked',lambda:r.verify_lineage_chain(x))
x=copy.deepcopy(base);x['factors']=[[35,1],[13,1]];probe('composite_factor_record_unbound_to_primality',lambda:r.verify_gcd_factorization(x))
print(json.dumps(results,indent=2))
