"""Mathematical receipt type/shape contract consistency checks."""
import copy
import json
import sys
sys.path.insert(0,sys.argv[1])
import w100_compact_amo_binder as b

base=b.build_signed_bundle_v2(12,b.VERIFIED_MINIMAL_UNSAT_CORES[12],'commander4',True,b.VERIFIED_DELETION_WITNESSES[12])

def adjust(bundle,key):
    if key=='bit_length_numeric_alias':bundle['gcd_bit_length']=float(bundle['gcd_bit_length'])
    if key=='prime_record_numeric_alias':bundle['prime_records'][0]['valuation']=float(bundle['prime_records'][0]['valuation'])
    if key=='cover_coordinate_numeric_alias':bundle['cover_map'][0]['point'][0]=float(bundle['cover_map'][0]['point'][0])
    if key=='mapping_value_numeric_alias':bundle['var_map_entries'][0][2]=float(bundle['var_map_entries'][0][2])
    if key=='primary_range_numeric_alias':bundle['primary_range'][0]=float(bundle['primary_range'][0])
    if key=='malformed_namespace':bundle['primary_range']=[1];bundle['aux_range']=[20,21]
    if key=='extra_top':bundle['extra']=0
    if key=='num_vars_float':bundle['num_vars']=float(bundle['num_vars'])
    if key=='point_float':bundle['points'][0][0]=float(bundle['points'][0][0])
    if key=='del_witness_float':bundle['deletion_witnesses']['0,0']['m']=float(bundle['deletion_witnesses']['0,0']['m'])
    if key=='del_witness_out_of_range':bundle['deletion_witnesses']['0,0']['m']+=455
results={}
for name in ('bit_length_numeric_alias','prime_record_numeric_alias','cover_coordinate_numeric_alias','mapping_value_numeric_alias','primary_range_numeric_alias','malformed_namespace','extra_top','num_vars_float','point_float','del_witness_float','del_witness_out_of_range'):
    bundle=copy.deepcopy(base)
    adjust(bundle,name)
    try:
        r=b.verify_bound_bundle_v3(bundle)
        results[name]={'status':r['status'],'error':r.get('error_code')}
    except Exception as e:
        results[name]={'status':'EXCEPTION','error':type(e).__name__}
print(json.dumps(results,sort_keys=True,indent=2))
