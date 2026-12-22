from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[2]
src=BASE/'w20/W20A-08_joint57_5group_lp/w20a08_joint57_5group_lp.py'
code=src.read_text()
w15=BASE.parent/'w17audit/w14w15/03_cardinality_free_b0b_bbmst/w15b03_heavy16_and_affine'
w18=BASE/'w18/Erdos203_Wave18_Council_Results/02_division2_explorations'
w19=BASE/'w19/W19A-05/w19a05_joint_q57_all_offsets_results.json'
rho=BASE.parent/'w17audit/deliver/rho_table.json'
for name,new in [('W15B03_DIR',repr(str(w15))),('W18A05_DIR',repr(str(w18))),('W19A05_JSON','Path('+repr(str(w19))+')'),('RHO_PATH','Path('+repr(str(rho))+')'),('OUT_JSON','Path('+repr(str(Path(__file__).with_name('replay.json')))+')')]:
 import re
 code=re.sub(r'^'+name+r' = .*$',name+' = '+new, code,flags=re.M)
code=code.replace('        table.append({','        table.append({\n            "mu": [str(v) for v in mu],\n            "lam": [str(v) for v in lam],')
# source and solve reconstructed; retain every exact coefficient and b data
code=code.replace('    w19_by_d =', '''
    Path(__file__).with_name('constraints.json').write_text(json.dumps({
      "states": states, "eq_specs":eq_specs, "ub_specs":ub_specs,
      "b_eq_exact":[str(v) for v in b_eq_exact],"b_ub_exact":[str(v) for v in b_ub_exact],
      "alpha_exact":[str(v) for v in alpha_exact]
    }))
    w19_by_d =''')
exec(compile(code,str(src),'exec'),globals())
