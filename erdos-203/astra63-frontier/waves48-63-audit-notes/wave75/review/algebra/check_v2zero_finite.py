"""Necessary weight-6 consistency for v2=0 and v3!=0.
Re-evaluates the pinned ledger roots; no claim of enumerating all primes.
"""
from pathlib import Path
import sys,json,importlib.util
from itertools import combinations
BASE=Path(sys.argv[1])
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m
M=load('m', BASE/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py')
ledger=[json.loads(s) for s in (BASE/'wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl').read_text().splitlines()]
stats={}
for rec in ledger:
    a,b,c,d=rec['tup']
    for sq,roots in rec['roots'].items():
        q=int(sq)
        if q<=max(a,b,c,d): continue
        for m in roots:
            if M.eval_k_mod_q(a-1,b-1,c,d,m,q)!=0: continue
            mat3=M.build_mk_fq(a,b,c,d,3,m,q)
            rk3,ns3=M.rref_fq(mat3,q)
            if len(ns3)!=1:
                status='NO_V3' if len(ns3)==0 else 'NULLITY_GT1'
                print(rec['row'],rec['tup'],q,m,status)
                continue
            u3=ns3[0]
            mat6=M.build_mk_fq(a,b,c,d,6,m,q)
            r6=M.rhs6_fq([0]*4,u3,[0]*4,a,b,c,d,m,q)
            old=M.solve_fq(mat6,r6,q)[0]
            active=[j for j,n in enumerate((a,b,c,d)) if n>=6]
            rhs=[(r6[t]-sum(mat6[t][j]*u3[j]**2 for j,n in enumerate((a,b,c,d)) if j<2 and 3<=n<6))%q for t in range(7)]
            mat=[[row[j] for j in active] for row in mat6]
            new=M.solve_fq(mat,rhs,q)[0]
            stats[(old,new)]=stats.get((old,new),0)+1
            print(rec['row'],rec['tup'],q,m,'old',old,'corrected',new,'u3',u3,'active',active)
print('STATUS_COUNTS',stats)
