"""Verify consistency of local mathematical audit reports, not remote systems."""
import json,sys,pathlib,copy
sys.path.insert(0,sys.argv[1])
import w81_gate_validator as gv
d=json.loads(pathlib.Path(sys.argv[2]).read_text())
records=d['unified_gate']['tracks']
old=[('T04','exhaustive_proper_prime_rank_drop_keys',0),('T04','missing_vs_w76_keys',75),('T03','v2zero_v3nonzero_survivors',1),('T05','strict_drop_below_fixed_lb_orbits',0),('T06','m6_w64_unfiltered_bound',0),('T07','sum_of_exponents',0),('T08','neg_tests_total',None),('T09','negative_schema_tests_rejected',0)]
new=[('T01','strata_completely_factored',0),('T01','bezout_identities_verified',0),('T01','w4_consistent_exceptions_total',0),('T01','exceptional_proper_primes_total',0),('T05','tie_fixed_lb_orbits',0)]
out=[]
for name,cases in [('previous',old),('new',new)]:
 for tid,key,val in cases:
  r=copy.deepcopy(records[tid])
  if val is None:r.pop(key,None)
  else:r[key]=val
  try:gv.validate_track_result(tid,0,json.dumps(r),'');accepted=True
  except gv.GateValidationError:accepted=False
  out.append({'group':name,'track':tid,'field':key,'value':val,'accepted':accepted})
outer=copy.deepcopy(d);outer['unified_gate']['tracks']['T03']['v2zero_v3nonzero_survivors']=1
try:gv.validate_outer_dispatch_result(outer,outer['head'],450);accepted=True
except gv.GateValidationError:accepted=False
out.append({'group':'previous','outer_nested_contradiction_accepted':accepted})
print(json.dumps(out,indent=2))
