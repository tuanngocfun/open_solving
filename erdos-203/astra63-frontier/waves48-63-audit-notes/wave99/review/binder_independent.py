"""Independent finite mathematical check of Wave 99 proof receipt metadata.
Run: PYTHONPATH=path/to/incoming python -B binder_independent.py
"""
import copy, itertools, json, math, random
import w99_compact_amo_binder as b

def prime_pool(L):
    v=math.gcd(2**L-1,3**L-1)
    p=2
    out=[]
    while p*p<=v:
        if v%p==0:
            out.append(p)
            while v%p==0: v//=p
        p+=1
    if v>1: out.append(v)
    return out

def oracle(L, pts):
    ps=prime_pool(L)
    full=(1<<len(pts))-1
    masks={0}
    for p in ps:
        bins={0:0}
        for i,(a,c) in enumerate(pts):
            residue=(-pow((pow(2,a,p)*pow(3,c,p))%p,-1,p))%p
            bins[residue]=bins.get(residue,0)|(1<<i)
        masks={m|k for m in masks for k in bins.values()}
        if full in masks: return 'SAT'
    return 'SAT' if full in masks else 'UNSAT'

def receipts():
    n=0
    counts={'SAT':0,'UNSAT':0}
    rnd=random.Random(20270101)
    for L in [1,3,5,6,8,10,12,18,24,36,48]:
        grid=list(itertools.product(range(3),repeat=2))
        trials=[[],grid[:1],grid]
        trials += [sorted(rnd.sample(grid,rnd.randrange(len(grid)+1))) for _ in range(10)]
        for pts in trials:
            expected=oracle(L,pts)
            for enc in b.SUPPORTED_ENCODINGS:
                z=b.build_signed_bundle(L,pts,enc)
                got=b.verify_bound_bundle_v2(z)
                if got['status']!='PASS' or got['result']!=expected: raise RuntimeError((L,pts,enc,expected,got))
                n+=1
                counts[expected]+=1
    return {'checked':n,'outcomes':counts}

def receipt_digest(z):
    fields=('schema_version','period','points_sha256','amo_encoding','result','claimed_inclusion_minimal','g_sha256','prime_records_sha256','incidence_sha256','cnf_sha256','proof_sha256','witnesses_sha256')
    z['canonical_receipt_sha256']=b.canonical_sha256({k:z[k] for k in fields})

def check_serialization():
    # Metadata consistency on a genuine finite UNSAT result, not an alternate mathematical claim.
    base=b.build_signed_bundle(12,b.VERIFIED_MINIMAL_UNSAT_CORES[12],'commander4',True,b.VERIFIED_DELETION_WITNESSES[12])
    cases={}
    for field,value in [('num_vars',0),('num_clauses',0),('gcd_bit_length',9.0),('unexpected_field','unrecognized')]:
        z=copy.deepcopy(base); z[field]=value
        cases[field]=b.verify_bound_bundle_v2(z)
    z=copy.deepcopy(base); z['prime_records'][0]['valuation']=float(z['prime_records'][0]['valuation'])
    cases['noninteger_valuation']=b.verify_bound_bundle_v2(z)
    z=copy.deepcopy(base); z['points'][0][0]=0.25
    z['points_sha256']=b.canonical_sha256(z['points']); receipt_digest(z)
    cases['fractional_point']=b.verify_bound_bundle_v2(z)
    z=copy.deepcopy(base); z['points'][0].append(99)
    z['points_sha256']=b.canonical_sha256(z['points']); receipt_digest(z)
    cases['extra_point_coordinate']=b.verify_bound_bundle_v2(z)
    z=copy.deepcopy(base); z['claimed_inclusion_minimal']=1; receipt_digest(z)
    cases['nonboolean_minimality']=b.verify_bound_bundle_v2(z)
    return cases
if __name__=='__main__':
    print(json.dumps({'finite_oracle':receipts(),'metadata_checks':check_serialization()},indent=2,sort_keys=True))
