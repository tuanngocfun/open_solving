import sys,itertools,json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'source'))
from w78_t04_projection_necessity_q13 import *
# Condition 2 permits an off-canonical D residue because |D_orig|=6 < 7.
# Check all such added residues, plus multisets of extra lift slots at total <=16.
out=[]
for r in sorted(set(range(13))-set(CANON_D)):
    base=(CANON_A,CANON_B,CANON_C,tuple(sorted((*CANON_D,r))))
    slots=[(j,z) for j in (2,3) for z in base[j]]
    for K in range(14,17):
        tested=0
        for ex in itertools.combinations_with_replacement(slots,K-14):
            tested+=1
            result=search_lift(ex,base)
            if result is not None:
                m,s=result
                result={'D_added':r,'K':K,'test':tested,'extra':ex,'m':m,'sets':s,'footprint':check_footprint(s,m)}
                print(json.dumps(result,sort_keys=True),flush=True)
                sys.exit(0)
        out.append((r,K,tested)); print(json.dumps({'unsat':out[-1]}),file=sys.stderr,flush=True)
print(json.dumps({'all_unsat':out}))
