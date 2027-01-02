"""Independent arithmetic review of three W85 block promotions."""
import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from collections import deque

LIMIT = 22_000_000


def need(condition, why):
    if not condition:
        raise ValueError(why)


def trial_factor(n):
    factors = {}
    j = 2
    while j*j <= n:
        while n % j == 0:
            factors[j] = factors.get(j,0)+1
            n //= j
        j = 3 if j == 2 else j+2
    if n > 1:
        factors[n] = factors.get(n,0)+1
    return factors


def subgroup(primes):
    one = (1,)*len(primes)
    todo = deque([one])
    visited = {one}
    while todo:
        x = todo.popleft()
        for b in (2,3):
            y = tuple(b*a % p for a,p in zip(x,primes))
            if y not in visited:
                visited.add(y)
                todo.append(y)
    return len(visited)


def main():
    a = argparse.ArgumentParser()
    a.add_argument('--repo',type=Path,required=True)
    a.add_argument('--promoted',type=Path,required=True)
    a.add_argument('--new',type=Path,required=True)
    a.add_argument('--gcd',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    x=a.parse_args()
    base=x.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    prev=json.loads((base/'wave84/review/ge100/independent.json').read_text())
    new=json.loads(x.new.read_text())
    old_ids={r['L'] for r in prev['certified_rows']+prev['promoted_full_G']}
    new_ids={r['L'] for r in new['rows']}
    need(len(old_ids)==25 and len(new_ids)==10 and not old_ids & new_ids,'35 prior IDs')
    prev_ids=old_ids|new_ids
    path=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
    population={}
    for s in (17,18,19):
        for l in map(int,(path/f's{s}_ge100.txt').read_text().split()):
            need(l not in population,'duplicate population period')
            population[l]=s
    need(len(population)==557,'population count')
    rows=json.loads(x.promoted.read_text())['rows']
    ids={r['L'] for r in rows}
    gs={int(l):int(g,16) for l,g in (line.split() for line in x.gcd.read_text().splitlines())}
    need(len(rows)==len(ids)==3 and not (ids & prev_ids) and set(gs)==ids and prev_ids|ids<=population.keys(),'disjoint period IDs')
    result=[]
    for r in rows:
        l=r['L']
        g=gs[l]
        need(g==int(r['gcd_hex'],16) and g.bit_length()==r['gcd_bits'],'modular GMP GCD mismatch')
        need(hashlib.sha256(hex(g).encode()).hexdigest()==r['gcd_sha256'],'GCD hash')
        need(population[l]==r['shard'] and l<LIMIT,'shard or valuation premise')
        known={p:(e,v) for p,e,v in r['known_factors']}
        need(len(known)==len(r['known_factors']),'known duplicates')
        for p,(e,v) in known.items():
            need(5<=p<=LIMIT and trial_factor(p)=={p:1} and v>=1,'known prime')
            need(l%e==0 and (p-1)%e==0,'joint order divisibility')
            need(pow(2,e,p)==pow(3,e,p)==1,'joint order existence')
            for q in trial_factor(e):
                need(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1,'joint order minimality')
        # Residual bins happen to be small primes; check independently rather than
        # trust AP caps or factor R with an expensive trial division up to sqrt(R).
        bins=r['bins']
        bproduct=math.prod(b['product'] for b in bins)
        need(bproduct==r['residual'] and all(b['product']>LIMIT for b in bins),'residual product')
        need(len({b['product'] for b in bins})==len(bins),'residual repeated')
        residual={}
        ap=Fraction(0)
        for b in bins:
            p=b['product'];e=b['e']
            need(trial_factor(p)=={p:1},'residual deterministic primality')
            need(l%e==0 and (p-1)%e==0,'residual order divisibility')
            need(pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in trial_factor(e)),'residual order')
            step=math.lcm(2,e);first=((LIMIT-1)//step+1)*step+1
            need(first<=p<first*(first+step) and b['distinct_prime_cap']==1 and Fraction(b['mass_cap'])==Fraction(1,e),'AP cap')
            residual[p]=(e,1);ap+=Fraction(1,e)
        need(not known.keys() & residual.keys(),'factor overlap')
        need(math.prod(p**v for p,(e,v) in (known|residual).items())==g,'factor product')
        used=set();sav=Fraction(0);images=[]
        for b in r['blocks']:
            ps=b['primes'];es=b['orders']
            need(len(set(ps))==len(ps)==len(es) and not (used&set(ps)) and all(known[p][0]==e for p,e in zip(ps,es)),'block disjointness and actual order')
            used.update(ps)
            image=subgroup(ps)
            need(image==math.prod(es)==b['subgroup_size'],'full Cartesian via independent BFS')
            saving=sum((Fraction(1,e) for e in es),Fraction())-1+math.prod(Fraction(e-1,e) for e in es)
            need(saving==Fraction(b['saving']),'saving')
            sav+=saving;images.append(image)
        additive=sum((Fraction(1,e) for e,v in known.values()),Fraction())
        bound=additive-sav+ap
        need(additive==Fraction(r['additive']) and sav==Fraction(r['savings']) and additive-sav==Fraction(r['known_bound']) and ap==Fraction(r['tail_bound']) and bound==Fraction(r['bound'])<1 and r['excluded'] is True,'strict bound')
        result.append(dict(L=l,known_primes=len(known),residual_factors={p:e for p,(e,v) in residual.items()},Cartesian_image_sizes=images,bound=str(bound),strict=True))
    x.out.write_text(json.dumps(dict(status='PASS',prior_ids=35,promoted_ids=3,union_ids=38,population_ids=557,remaining=519,rows=result),indent=2)+'\n')
if __name__=='__main__':
    main()
