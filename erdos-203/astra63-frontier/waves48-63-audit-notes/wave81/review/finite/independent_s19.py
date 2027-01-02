"""Independent public-set and factor-support consistency review."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import os,json, math, sympy
base=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
d=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
groups={}
for i in (17,18,19):
    for suff in ('ge100','in95_100'):
        name=f's{i}_{suff}.txt'
        a=list(map(int,(d/name).read_text().split()))
        if a!=sorted(set(a)):raise ValueError(name)
        groups[name]=set(a)
if any(a&b for a,b in combinations(groups.values(),2)):raise ValueError('overlap')
gap=groups['s19_in95_100.txt']-set(map(int,(base/'wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt').read_text().split()))
cert=json.loads((base/'wave79/review/finite/exact_support_certificate.json').read_text())
rows=cert['rows']
if [r['L'] for r in rows]!=sorted(gap):raise ValueError('gap')
gmp={int(l):int(bits) for l,bits,v in (x.split('\t') for x in (base/'wave80/review/finite/gmp-product-equality.tsv').read_text().splitlines()) if v=='EXACT_MATCH'}
if set(gmp)!=gap:raise ValueError('gmp coverage')
orders={}; qs={}; exp_sum=0; occ=0; maxval=0
for r in rows:
    l=r['L']; prod=1; q=Fraction(0); seen=set()
    for p,e,v in r['prime_powers']:
        if p in seen or v<1 or l%e:raise ValueError('invalid triple')
        seen.add(p)
        if p not in orders:
            if not sympy.isprime(p):raise ValueError('composite')
            orders[p]=math.lcm(int(sympy.n_order(2,p)),int(sympy.n_order(3,p)))
        if orders[p]!=e:raise ValueError('nonminimal joint order')
        pv=p**v
        if pow(2,l,pv)!=1 or pow(3,l,pv)!=1:raise ValueError('not divisor')
        if pow(2,l,pv*p)==1 and pow(3,l,pv*p)==1:raise ValueError('valuation too small')
        prod*=pv; q+=Fraction(1,e); exp_sum+=v; occ+=1;maxval=max(maxval,v)
    if prod!=int(r['product']) or prod.bit_length()!=r['G_bits'] or prod.bit_length()!=gmp[l] or q!=Fraction(r['qTot']) or q>=1:raise ValueError('product/charge mismatch')
    qs[l]=q
worst=max(qs,key=qs.get)
print(json.dumps({'public_ids':len(set.union(*groups.values())),'ge100':sum(len(v) for k,v in groups.items() if 'ge100' in k),'groups':{k:len(v) for k,v in groups.items()},'gap_count':len(gap),'distinct_primes':len(orders),'occurrences':occ,'sum_of_exponents':exp_sum,'max_valuation':maxval,'worst_period':worst,'worst_qtot':str(qs[worst]),'status':'PASS'},sort_keys=True))
