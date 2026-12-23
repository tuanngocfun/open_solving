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
code=code.replace('    m_eq = len(eq_specs)', '''
    extra_safe=tail*D0
    for g in p_tiny+rest_ab:
        hs2=aff.kernel_points(16,g[7],(1,0,0))
        hs3=aff.kernel_points(9,g[8],(1,0,0))
        extra_safe+=aff.compute_exact_alpha_for_H(hs2,hs3)*D0/F(g[1])
    Path(__file__).with_name('extra_safe.json').write_text(json.dumps({'safe_aff':str(extra_safe),'safe_f':float(extra_safe),'legacy':str(m1_extra_aff),'legacy_f':float(m1_extra_aff)}))
    from itertools import combinations
    cond_specs = []
    cond_B = []
    for i, grp in enumerate(grps):
        total=F(0)
        for g in grp:
            hs2=aff.kernel_points(16,g[7],(1,0,0))
            hs3=aff.kernel_points(9,g[8],(1,0,0))
            total+=aff.compute_exact_alpha_for_H(hs2,hs3)*D0*F(len(hs2)*len(hs3),N_TOT)
        v=[0]*ng
        v[i]=1
        cond_specs.append(tuple(v));cond_B.append(total)
        for j in range(i,ng):
            pairs=combinations(grp,2) if i==j else ((g,h) for g in grp for h in grps[j])
            total=F(0)
            for g,h in pairs:
                hs2=aff.kernel_points(16,g[7],h[7])
                hs3=aff.kernel_points(9,g[8],h[8])
                total+=aff.compute_exact_alpha_for_H(hs2,hs3)*D0*F(len(hs2)*len(hs3),N_TOT)
            v=[0]*ng
            v[i]+=1;v[j]+=1
            cond_specs.append(tuple(v));cond_B.append(total)
    Path(__file__).with_name('conditional_moments.json').write_text(json.dumps({'specs':cond_specs,'B':[str(v) for v in cond_B]}))
    return
    m_eq = len(eq_specs)''')
exec(compile(code,str(src),'exec'),globals())
