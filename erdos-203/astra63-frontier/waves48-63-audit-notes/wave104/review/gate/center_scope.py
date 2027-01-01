import collections,itertools,json,pathlib,subprocess,sys,tempfile
p=pathlib.Path('/tmp/w104audit/source/w104_hardened_verifier_v3_1.py')
scope='UNIVERSAL_SUBSET_OVER_PINNED_HEAVY_POOL'
def weight(V,q): return max(collections.Counter(v%q for v in V).values(),default=0)
def eval_max(R,C,cs,base,E,K,empty):
    V=[2**a*3**b for a in range(R) for b in range(C)]
    Rs=[range(c) if empty else sorted({v%c for v in V}) for c in cs]
    return max((len(V)-len(T)+sum(weight(T,q) for q in base if q not in cs)+sum(sorted((weight(T,q) for q in E),reverse=True)[:K]),r) for r in itertools.product(*Rs) for T in [[v for v in V if all(v%q!=x for q,x in zip(cs,r))]])
found=None
for R,C in itertools.product(range(1,8),repeat=2):
    for cs,base,E in [([5],[5,7,11],[13,17,19]),([5,7],[5,7,11],[13,17,19]),([5,7],[5,7,11,13],[17,19,23,29])]:
        for K in range(len(E)+1):
            allres=eval_max(R,C,cs,base,E,K,True)
            nonempty=eval_max(R,C,cs,base,E,K,False)
            if allres[0]>nonempty[0]:
                found=dict(grid_shape=[R,C],centers=cs,base_primes=base,candidate_pool=E,K=K,all_residue_max=allres,nonempty_max=nonempty)
                break
        if found: break
    if found: break
print(json.dumps(found))
pathlib.Path('center_scope.json').write_text(json.dumps(found,indent=2)+'\n')
