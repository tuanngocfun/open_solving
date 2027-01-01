"""Local mathematical summary coverage checks, not end-to-end certificate verification."""
import json, sys
from pathlib import Path
source = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1].parent/'source'
sys.path.insert(0,str(source))
import w104_redteam_gate_v4 as m
import w104_master_regression as master
tests=[]
def run(label,fn):
    try:
        output=fn()
        tests.append({'label':label,'validator_result':'ACCEPT','output':output})
    except Exception as e:
        tests.append({'label':label,'validator_result':'REJECT','exception':type(e).__name__,'message':str(e)})
state=m.make_clean_state()
run('stock Lean full source static check',lambda:m.validate_lean_concrete_patch((source/'W104TopKResidual.lean').read_text()))
run('master stock Lean full source static check',lambda:master.audit_lean_file(source/'W104TopKResidual.lean'))
run('summary zero rows',lambda:m.validate_h3_replay_fail_closed(dict(state['h3_replay'],total_rows=0,rows_exact_matched=0)))
run('summary negative unfactored',lambda:m.validate_h3_replay_fail_closed(dict(state['h3_replay'],unfactored_count=-1)))
run('another cofactor arithmetic only',lambda:m.validate_h3_pinned_support({'row':32,'cofactor':15,'factors':[{'prime':3,'exp':1},{'prime':5,'exp':1}]}))
run('global exclusion boolean without numerical bound',lambda:m.validate_unbounded_k_guard(dict(state['unbounded_k'],claimed_global_exclusion=True,independent_k_bound_present=True)))
run('lineage short prefix only',lambda:m.validate_governance_and_lineage(dict(state['governance'],lineage_anchors=['9e7f61a'])))
run('topK explicit provided empty list',lambda:m.validate_per_center_topk_residual({'K':3,'base_u_and_core':100,'admissible_residuals':[],'claimed_topk_sum':0,'claimed_center_bound':100}))
print(json.dumps(tests,indent=2))
