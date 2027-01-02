"""Pure local report-contract unit tests; no network or production interaction."""
import copy, json, pathlib, sys
sys.path.insert(0,str(pathlib.Path(sys.argv[1]).resolve()))
import w80_gate_validator as gv
d=json.loads(pathlib.Path(sys.argv[2]).read_text())
base=d['unified_gate']['tracks']
cases=[
 ('T02','exhaustive_proper_prime_rank_drop_keys',0),
 ('T02','missing_vs_w76_keys',75),
 ('T03','v2zero_v3nonzero_survivors',1),
 ('T05','strict_drop_below_fixed_lb_orbits',0),
 ('T06','m6_w64_unfiltered_w80_bound',0),
 ('T07','sum_of_exponents',0),
 ('T08','neg_tests_total',None),
 ('T09','negative_schema_tests_rejected',0),
]
out=[]
for tid,key,value in cases:
 r=copy.deepcopy(base[tid])
 if value is None: r.pop(key)
 else: r[key]=value
 try: gv.validate_track_result(tid,0,json.dumps(r),''); accepted=True
 except gv.GateValidationError: accepted=False
 out.append({'track':tid,'field':key,'changed_to':value,'accepted':accepted})
outer=copy.deepcopy(d);outer['unified_gate']['tracks']['T03']['v2zero_v3nonzero_survivors']=1
outer['unified_gate']['tracks']['T03']['checks']={'zero_v2zero_v3nonzero_survivors':False}
try: gv.validate_outer_dispatch_result(outer,outer['head'],375); accepted=True
except gv.GateValidationError: accepted=False
out.append({'outer_nested_contradiction_accepted':accepted})
print(json.dumps(out,indent=2))
