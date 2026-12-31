"""Independent cross-receipt / grid and unpruned width-2 check."""
from pathlib import Path
import hashlib,json, math
from itertools import product
from collections import defaultdict
F=Path(__file__).resolve().parent
P=json.loads((F/'thresholds.json').read_text())
Q=json.loads((F/'thresholds_cpp.json').read_text())
def req(ok,msg):
    if not ok: raise ValueError(msg)
def points(L,n):
    s=math.isqrt(n)+1
    return [(i//s%L,i%s%L) for i in range(n)]
def masks(pts,p):
    d=defaultdict(int)
    for i,(a,b) in enumerate(pts):
        # positive products with a single exact inverse; independently checked.
        r=(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p
        req((r*pow(2,a,p)*pow(3,b,p)+1)%p==0,'residue')
        d[r]|=1<<i
    d[0]=0
    return d
out=[]
count=0
for pool in Q['pools']:
    L=pool['period']
    G=math.gcd(2**L-1,3**L-1)
    factors=pool['factors']
    req(math.prod(p**e for p,e in factors)==G,'factor product')
    req(len({p for p,e in factors})==len(factors),'repeat')
    for p,e in factors:
        req(p>3 and all(p%d for d in range(2,math.isqrt(p)+1)), 'not prime')
        req(pow(2,L,p)==pow(3,L,p)==1,'period')
    primes=[p for p,e in factors]
    for c in pool['cases']:
        C=c['centers']; n=c['n']; w=len(C)
        trial=next(r for r in P['rows'] if r['period']==L and r['width']==w)
        winner=trial['winner']
        pts=points(L,n)
        req(len(set(pts))==n,'duplicated point')
        digest=hashlib.sha256(json.dumps(pts,separators=(',',':')).encode()).hexdigest()
        req(digest==winner['point_digest'],'point digest')
        B={p:masks(pts,p) for p in primes}
        H=sum(max(x.bit_count() for x in b.values()) for b in B.values())
        req(c['H']==winner['H']==H,'H')
        req(c['max_upper']==winner['fan_upper']==n-1 and c['min_cost']==winner['min_cost']==H-n+1,'margin')
        req(c['strict'] and winner['strict_unsat'],'strict')
        req(c['assignments']==winner['assignments']==math.prod(len(B[p]) for p in C),'assignment count')
        # Attaining center tuple: re-evaluate each solver witness and outside maxima independently.
        for ws in (dict(zip(primes,c['witness_m_residues'])),{int(k):v for k,v in winner['witness'].items()}):
            req(set(ws)==set(primes),'witness pool')
            u=0
            for p in C: u|=B[p].get(ws[p],0)
            val=u.bit_count()+sum(max((x&~u).bit_count() for x in B[p].values()) for p in primes if p not in C)
            req(val==n-1,'witness score')
        # Independent, unpruned enumeration for both width2 certificates.
        if w==2:
            upper=-1
            for masks_tuple in product(*(B[p].values() for p in C)):
                u=0
                for x in masks_tuple:u|=x
                val=u.bit_count()+sum(max((x&~u).bit_count() for x in B[p].values()) for p in primes if p not in C)
                upper=max(upper,val)
                count+=1
            req(upper==n-1,'unpruned maximum')
        coarse=trial['coarse_trials']; refined=trial['refined_trials']
        req(all(not x['strict_unsat'] for x in coarse[:-1]) and coarse[-1]['strict_unsat'],'coarse')
        req([x['n'] for x in coarse]==list(range(400,coarse[-1]['n']+1,25)),'coarse sizes')
        req([x['n'] for x in refined]==list(range(max(400,coarse[-1]['n']-24),n+1 if n<coarse[-1]['n'] else n)),'refine sizes')
        req(all(not x['strict_unsat'] for x in refined[:-1]),'refine')
        req((refined and refined[-1]['strict_unsat'] if n<coarse[-1]['n'] else all(not x['strict_unsat'] for x in refined)),'first tested')
        out.append({'L':L,'n':n,'width':w,'U':n-1,'H':H,'assignments':c['assignments'],'point_digest':digest,'unpruned_width2_recomputed':w==2})
print(json.dumps({'rows':out,'unpruned_assignments':count,'trials':sum(len(r['coarse_trials'])+len(r['refined_trials']) for r in P['rows']),'scope':'explicit witnesses, no global minimum'},indent=2,sort_keys=True))
