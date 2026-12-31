#!/usr/bin/env python3
"""Independent mathematical oracle for W97 RUP-only certificates; no network."""
import itertools, json, subprocess, sys, tempfile, pathlib, random, collections, math
if len(sys.argv)!=3:
    raise SystemExit("usage: rup_oracle.py W97_SOURCE_DIR COMPILED_CPP_CHECKER")
sys.path.insert(0,sys.argv[1])
import w97_canonical_cnf_builder as cnf
import w97_cdcl_rup_solver as solver
import w97_rup_lrat_checker as checker
cpp=sys.argv[2]
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def eval_cl(cl,model):
    return any((l>0)==model[abs(l)] for l in cl)
def brute(n,f):
    return any(all(eval_cl(c,m) for c in f) for bits in itertools.product((False,True),repeat=n) for m in [dict(enumerate(bits,start=1))])
def cc_result(dim,p):
    with tempfile.TemporaryDirectory() as d:
        f=pathlib.Path(d)/"instance.cnf"; g=pathlib.Path(d)/"proof.lrat"
        f.write_text(dim);g.write_text(p)
        out=subprocess.run([cpp,str(f),str(g)],capture_output=True,text=True,check=False)
        return json.loads(out.stdout)
def general_dimacs(n,f):
    return f'p cnf {n} {len(f)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in f)
def closure(database,cl):
    # All database clauses, not supplied hints. Signed literal set.
    true={-x for x in cl}
    if any(-x in true for x in true): return True
    while True:
        new=[]
        for c in database:
            if any(x in true for x in c):continue
            open_lits={x for x in c if -x not in true}
            if len(open_lits)==0:return True
            if len(open_lits)==1:new.append(next(iter(open_lits)))
        if any(-x in true or -x in new for x in new): return True
        next_true=true|set(new)
        if next_true==true:return False
        true=next_true
def independent_proof(orig,proof):
    active={i+1:c for i,c in enumerate(orig)}
    n=0; empty=False
    for line in proof.splitlines():
        a=line.split()
        if not a or a[0]=='c':continue
        if a[1]=='d':
            for x in a[2:-1]:del active[int(x)]
            continue
        ident=int(a[0]); z=a.index('0'); cl=[int(x) for x in a[1:z]]
        require(closure(active.values(),cl), f"RUP failed at {ident}")
        active[ident]=cl;n+=1
        if not cl:empty=True
    require(empty,"no empty clause independently observed")
    return n
period_receipts={}
for L in (6,12,24,36,48):
    b=cnf.build_canonical_cnf(L,cnf.VERIFIED_MINIMAL_UNSAT_CORES[L])
    s=solver.solve_cnf_with_rup(b["manifest"]["num_vars"],b["clauses"])
    p=s["proof_text"]
    r=checker.verify_rup_proof(b["dimacs"],p)
    require(s["result"]=="UNSAT" and r["status"]=="PASS",L)
    require(cc_result(b["dimacs"],p)==r,f"C++ mismatch L{L}")
    additions=independent_proof(b["clauses"],p)
    require(additions==r["addition_steps"], "count mismatch")
    # Exhaustive choices on distinct represented residues, plus no selected target.
    vr=collections.defaultdict(list)
    for i,(prime,residue) in enumerate(b["var_list"],start=1):
        vr[prime].append(i)
    groups=[(0,*v) for v in vr.values()]
    pointsets=[set(c) for c in b['pos_clauses']]
    tested=0; sat=0; deletion=[0]*len(pointsets)
    for v in itertools.product(*groups):
        selected=set(v)
        misses=[i for i,cl in enumerate(pointsets) if not cl & selected];tested+=1
        if not misses:sat+=1
        if len(misses)==1:deletion[misses[0]]+=1
    require(sat==0 and all(deletion),('not minimal',L))
    period_receipts[str(L)]={**r,"enumerated_AMO_choices":tested,"minimum_deletion_witness_counts":deletion,"independent_full_database_additions":additions}
print(json.dumps({"periods":period_receipts},sort_keys=True),flush=True)
# Exhaustive complete subset families of 2-variable nonempty non-tautological clauses.
# Include ordinary empty clause / directly conflicting units separately.
two_clauses=[list(c) for k in (1,2) for c in itertools.combinations((1,-1,2,-2),k) if not any(-l in c for l in c)]
families=[[two_clauses[i] for i in range(len(two_clauses)) if (mask>>i)&1] for mask in range(1<<len(two_clauses))]
rng=random.Random(97)
three=[list(c) for k in (1,2,3) for c in itertools.combinations((1,-1,2,-2,3,-3),k) if not any(-l in c for l in c)]
families3=[rng.sample(three,rng.randint(0,len(three))) for _ in range(768)]
ordinary_cases=[(2,f) for f in families]+[(3,f) for f in families3]+[(1,[[]]),(2,[[1],[-1],[2]]),(2,[[1],[-1],[-2],[2]])]
counts=collections.Counter();examples={}
for n,f in ordinary_cases:
    sat_ref=brute(n,f)
    s=solver.solve_cnf_with_rup(n,f,max_conflicts=1000)
    if s['result']=='SAT':
        counts['sat']+=1
        require(sat_ref and all(eval_cl(c,s['model']) for c in f),('incorrect model',f,s))
    elif s['result']=='UNSAT':
        require(not sat_ref,('false UNSAT',f,s))
        counts['unsat']+=1
        dim=general_dimacs(n,f)
        r=checker.verify_rup_proof(dim,s['proof_text'])
        if r["status"]=="PASS":
            counts['unsat_proof_pass']+=1
            independent_proof(f,s["proof_text"])
        else:
            counts['unsat_proof_rejected']+=1
            code=r['error_code']
            examples.setdefault(code,{'n':n,'clauses':f,'proof':s['proof_text'],'checker':r})
    else:
        counts[s['result']]+=1
print(json.dumps({'generic_exact_truth_counts':dict(counts),'examples':examples},sort_keys=True))
