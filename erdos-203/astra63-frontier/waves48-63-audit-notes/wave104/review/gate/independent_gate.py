import collections, itertools, json, subprocess, pathlib, sys, tempfile, random
source=pathlib.Path('/tmp/w104audit/source/w104_hardened_verifier_v3_1.py')
SCOPE='UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL'
PREFIX='RANKED_PREFIX_ONLY'
def points(R,C):
    return [(a,b) for a in range(R) for b in range(C)]
def val(pt):
    return (2**pt[0])*(3**pt[1])
def w(P,q):
    return max(collections.Counter(val(pt)%q for pt in P).values(),default=0)
def calculate(R,C,centers,base,cand,K):
    P=points(R,C)
    prefix=sorted(cand,key=lambda q:(-w(P,q),q))[:K]
    records=[]
    for res in itertools.product(*[range(p) for p in centers]):
        T=[pt for pt in P if not any(val(pt)%q==r for q,r in zip(centers,res))]
        b=len(P)-len(T)+sum(w(T,q) for q in base if q not in centers)
        pref=sum(w(T,q) for q in prefix)
        largest=max((sum(w(T,q) for q in Q),Q) for Q in itertools.combinations(cand,K))
        records.append(dict(res=res,B_pref=b+pref,B_univ=b+largest[0],base=b,prefix=prefix,prefix_rem=pref,alternative=list(largest[1]),alt_rem=largest[0]))
    return max(r['B_univ'] for r in records),max(r['B_pref'] for r in records),records
def run(obj, tmp):
    p=tmp/'cert.json';p.write_text(json.dumps(obj))
    r=subprocess.run([sys.executable,'-BO',str(source),'--mode','topk',str(p)],capture_output=True,text=True)
    return {'rc':r.returncode,'result':json.loads(r.stdout) if r.stdout else r.stderr}
with tempfile.TemporaryDirectory() as d:
    tmp=pathlib.Path(d)
    random.seed(104)
    rows=[]
    for R,C in itertools.product(range(1,6),repeat=2):
        for centers,base,cand in [([5],[5,7],[11,13,17,19]),([5,7],[5,7,11],[13,17,19]),([],[5],[7,11,13]),([7],[7,17],[5,11,13])]:
            for K in range(len(cand)+1):
                ub,pb,rs=calculate(R,C,centers,base,cand,K)
                core=dict(grid_shape=[R,C],centers=centers,base_primes=base,candidate_pool=cand,K=K)
                rows.append(dict(core,scope=SCOPE,B_topK=ub,strict_ok=ub<R*C,margin=R*C-ub))
                rows.append(dict(core,scope=PREFIX,B_topK=pb,strict_ok=pb<R*C,margin=R*C-pb))
    bundle=run({'topk_certificates':rows},tmp)
    result=bundle['result']
    print('full replay',len(rows),bundle['rc'],result.get('rows_verified'),result.get('code'))
    # Witness with actual correctly calculated universal B; a difference against prefix at one center alone cannot refute B.
    example=None
    for R,C in itertools.product(range(2,15),repeat=2):
        if example is not None: break
        cs=[5,7]; base=[5,7,11]; cand=[13,17,19,23,29]
        for K in (1,2,3):
            ub,pb,rs=calculate(R,C,cs,base,cand,K)
            for row in rs:
                if row['alt_rem']>row['prefix_rem'] and ub<R*C:
                    obj=dict(scope=SCOPE,grid_shape=[R,C],centers=cs,base_primes=base,candidate_pool=cand,K=K,
                        witness_center_residues=row['res'],alternative_Q=row['alternative'],prefix_Q=row['prefix'],
                        prefix_residual_sum=row['prefix_rem'],alternative_residual_sum=row['alt_rem'],B_topK=ub)
                    example={'cert':obj,'oracle':{'universal':ub,'ranked_prefix':pb,'witness':row},'gate':run(obj,tmp)}
                    break
            if example is not None: break
    print('wrong rejection',json.dumps(example))
    # Same actual input, full receipt (no witness), expected exact B accepted.
    full={k:v for k,v in example['cert'].items() if k not in ('witness_center_residues','alternative_Q','prefix_Q','prefix_residual_sum','alternative_residual_sum')}
    example['full_replay']=run(full,tmp)
    report={'small_full_rows':len(rows),'small_full_passed':result.get('rows_verified',0),'wrong_witness_rejection':example}
    pathlib.Path('independent_gate.json').write_text(json.dumps(report,indent=2)+'\n')
