#!/usr/bin/env python3
"""Independent math-only tiny CNF proof receipt checks; proposed patch is sandbox-only."""
from pathlib import Path
import importlib.util
import itertools
import json
import random
import sys
import tempfile

src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
import w97_cdcl_rup_solver as stock
import w97_rup_lrat_checker as check

old='''            if len(cl) == 0:
                self.orig_empty = True
            elif len(cl) == 1:
                if not self._enqueue(cl[0], cid):
                    self.initial_conflict = True
                    self.proof_lines.append(f"{self.next_cid} 0 {cid} {self.reason[abs(cl[0])]} 0")
                    self.next_cid += 1'''
new='''        # Allocate every original clause before emitting a learned clause ID.
        for cid, cl in self.clauses.items():
            if len(cl) == 0:
                self.orig_empty = True
                self.proof_lines.append(f"{self.next_cid} 0 {cid} 0")
                self.next_cid += 1
                break
            if len(cl) == 1 and not self._enqueue(cl[0], cid):
                self.initial_conflict = True
                self.proof_lines.append(f"{self.next_cid} 0 {cid} {self.reason[abs(cl[0])]} 0")
                self.next_cid += 1
                break'''
s=(src/'w97_cdcl_rup_solver.py').read_text()
if s.count(old)!=1:
    raise ValueError('expected source fragment changed')
def dimacs(n,c):
    return f'p cnf {n} {len(c)}\n' + ''.join(' '.join(map(str,x)) + (' ' if x else '') + '0\n' for x in c)
def satisfies(c,a):
    return all(any(a[abs(x)-1]==(x>0) for x in cl) for cl in c)
def truth(n,c):
    return any(satisfies(c,a) for a in itertools.product([False,True],repeat=n))
def result(mod,n,c,expected):
    r=mod.solve_cnf_with_rup(n,c)
    verified=(satisfies(c,[r["model"][v] for v in range(1,n+1)]) if r["result"]=="SAT" else check.verify_rup_proof(dimacs(n,c),r["proof_text"])['status']=="PASS")
    return r["result"],verified,r["proof_text"]
with tempfile.TemporaryDirectory(prefix="cdcl-peer-") as td:
    p=Path(td)/'local_math_patch.py';p.write_text(s.replace(old,new))
    spec=importlib.util.spec_from_file_location("local_math_patch",p)
    fixed=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixed)
    examples=[(1,[[]]),(2,[[1],[-1],[2]]),(2,[[1],[-1],[2],[-2]]),(2,[[1],[-1,2],[-2]])]
    sample=[]
    for n,c in examples:
        expected=truth(n,c)
        sample.append({'clauses':c,'truth_sat':expected,'stock':result(stock,n,c,expected),'proposed':result(fixed,n,c,expected)})
    # Distinct non-tautological clauses on two variables, with the empty clause included.
    cs=[list(x for x in options if x) for options in itertools.product([0,1,-1],[0,2,-2])]
    rng=random.Random(972)
    families=[(2,[cs[i] for i in range(len(cs)) if mask>>i&1]) for mask in range(1<<len(cs))]
    cs3=[list(x for x in options if x) for options in itertools.product([0,1,-1],[0,2,-2],[0,3,-3])]
    families += [(3,rng.sample(cs3,rng.randrange(len(cs3)+1))) for _ in range(200)]
    tally={}
    for label,mod in [('stock',stock),('proposed',fixed)]:
        cnt={'sat':0,'unsat':0,'wrong_or_unknown':0,'invalid_sat_model':0,'invalid_unsat_proof':0}
        for n,c in families:
            target=truth(n,c);cnt['sat' if target else 'unsat']+=1
            got,ok,_=result(mod,n,c,target)
            if got!=('SAT' if target else 'UNSAT'):cnt['wrong_or_unknown']+=1
            elif not ok:cnt['invalid_sat_model' if target else 'invalid_unsat_proof']+=1
        tally[label]=cnt
    print(json.dumps({'examples':sample,'total_families':len(families),'results':tally},indent=2))
