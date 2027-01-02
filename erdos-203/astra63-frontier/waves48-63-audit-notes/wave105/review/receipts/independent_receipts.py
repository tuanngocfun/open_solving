import collections
import itertools
import json
import pathlib
import subprocess
import tempfile
import sys
import importlib.util

src=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "../../src").resolve()
gate=src/"w105_proof_carrying_receipt_gate.py"
spec=importlib.util.spec_from_file_location("receiptgate",gate)
module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

def check(doc, mode="receipt"):
    with tempfile.TemporaryDirectory() as td:
        path=pathlib.Path(td)/"unit.json"
        path.write_text(json.dumps(doc))
        p=subprocess.run([sys.executable,"-BO",str(gate),"--mode",mode,str(path)],capture_output=True,text=True)
        return {"exit":p.returncode,"result":json.loads(p.stdout) if p.stdout else None,"stderr":p.stderr}

def points(shape):
    return tuple(2**i*3**j for i in range(shape[0]) for j in range(shape[1]))

def fibre(S,p):
    return max((sum(x%p==r for x in S) for r in set(x%p for x in S)),default=0)

def oracle(shape,C,P,E,K,nonempty):
    A=points(shape)
    residues=[sorted(set(x%p for x in A)) if nonempty else range(p) for p in C]
    maxima=[]
    for rs in itertools.product(*residues):
        T=[x for x in A if not any(x%p==r for p,r in zip(C,rs))]
        core=len(A)-len(T)
        base=sum(fibre(T,p) for p in P if p not in C)
        maxima.append(max(core+base+sum(fibre(T,q) for q in Q) for Q in itertools.combinations(E,K)))
    return max(maxima)

def make(shape,C,P,E,K,nonempty):
    return dict(receipt_kind="EXHAUSTIVE_CONDITIONAL_BOUND",grid_shape=shape,centers=C,base_primes=P,candidate_pool=E,K=K,center_convention="NONEMPTY_CORE_ONLY" if nonempty else "ALL_RESIDUES_INCLUDING_EMPTY",k_premise="CONDITIONAL_ON_K",manifest_sha256="a"*64,base_support_complete=True,candidate_pool_complete=True,claimed_max_B=oracle(shape,C,P,E,K,nonempty))

results={}
count=0
for shape in ([1,1],[1,2],[2,2],[2,3],[2,4],[3,3]):
    for C,P in (([5],[5,7,11]),([5,7],[5,7,11]),([],[5,7])):
        for K in range(4):
            for nonempty in (True,False):
                doc=make(shape,C,P,[13,17,19],K,nonempty)
                got=module.verify_exhaustive_conditional_bound(doc)
                if got["max_score"]!=doc["claimed_max_B"]:
                    raise RuntimeError((doc,got))
                count+=1
results["finite_oracle"]={"cases":count,"status":"PASS"}
fixture={}
for p in sorted((src/"fixtures_receipt").glob("*.json")):
    d=json.loads(p.read_text())
    fixture[p.name]=check(d)
results["packaged_fixtures"]=fixture
# Pure mathematical instance: L=12 has gcd(2^12-1,3^12-1)=455=5*7*13.
# Omitted base support means this is not evidence that L=12 is excluded.
d=make([2,2],[5],[5],[],0,False)
d.update(L=12,k_premise="INDEPENDENTLY_PROVED",independent_k_proof_sha256="b"*64)
results["explicit_subpool_only"]={"doc":d,"gate":check(d),"actual_gcd":__import__("math").gcd(2**12-1,3**12-1),"full_pool":[5,7,13],"full_cover_classes":{"5":1,"7":2,"13":3},"full_pool_bound":oracle([2,2],[5],[5,7,13],[],0,False)}
# A relaxed upper-envelope score exceeding B is not necessarily a violation of a true union bound.
r={"receipt_kind":"BOUND_REFUTATION","grid_shape":[1,1],"centers":[5],"base_primes":[5,7,11],"candidate_pool":[],"K":0,"center_residues":[0],"claimed_B":1}
results["refutation_relaxation_not_union"]={"doc":r,"gate":check(r),"true_union_max":1}
# Dual mathematical arithmetic spot check with no native recomputation.
row={"L":1,"n":2,"width":1,"centers":[5],"gcd_bit_length":3,"prime_count":1,"B_direct":1,"min_cost_dp":0,"B_from_dp":1,"margin":1,"strict_ok":True,"factors":[{"p":5,"v":1}]}
results["dual_metadata_only"]={"doc":[row],"gate":check([row],"dual"),"actual_gcd":1}
print(json.dumps(results,indent=2))
