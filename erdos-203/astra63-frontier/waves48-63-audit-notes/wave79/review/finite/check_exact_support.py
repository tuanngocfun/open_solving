#!/usr/bin/env python3
"""Independent all85 support/valuation certificate from public pinned W78 GCD bits.
A candidate product of certified, distinct prime-power support divides full G.
Since gcd(2^L-1,3^L-1) is coprime to 6, a remaining factor >=5 would force a
larger bit length; equality with the pinned independently produced full-GCD
bit count therefore proves exact product equality (conditional on those bits).
"""
import sys,hashlib,json,math
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
root=Path(sys.argv[1])
work=Path(sys.argv[2])
base=root/'erdos-203/astra63-frontier/waves48-63-audit-notes'
prior=base/'wave78/review/finite'
public=base/'wave67/provenance-w64/selected'
f1=public/'wave_64/w64_s3/replay_inputs/s19_in95_100.txt'
f2=public/'wave_62/w62_s5_dir2_s19/s19_in95_100.txt'
def need(cond,msg):
    if not cond: raise ValueError(msg)
def load_set(p,h,n):
    raw=p.read_bytes()
    need(hashlib.sha256(raw).hexdigest()==h,'public input hash')
    data=[int(v) for v in raw.split()]
    need(len(data)==len(set(data))==n,'public input count')
    return set(data)
a=load_set(f1,'89a72e2e837fc82d1ff2f928858cea6fe4754475e568479a2c1a9bbb74b9f77d',191)
b=load_set(f2,'668b1e51489f8ddb5521cf6abeb621d38b511b3afc4ed3e3f26a3d53cb4243b8',106)
need(b<=a,'public subset mismatch')
periods=sorted(a-b)
need(len(periods)==85,'public gap count')
prior_bytes=(prior/'independent-all85-charges.json').read_bytes()
need(hashlib.sha256(prior_bytes).hexdigest()=='f6dc899d7ccd41184994dc0dfe785194d7c15876c1f16c3298b31a19df3fe11c','prior full-GCD evidence pin')
data=json.loads(prior_bytes)
need([x['L'] for x in data]==periods,'pinned W78 row ordering')
groups=defaultdict(dict)
for line in (work/'known_order_census.tsv').read_text().splitlines():
    l,p,e=map(int,line.split())
    need(l in periods and p not in groups[l],'duplicate/nonpublic key')
    need(5<=p<=22000000 and e>=1 and l%e==0 and (p-1)%e==0,'range/order')
    groups[l][p]=e
verified={}
def prime(p):
    if p not in verified:
        verified[p]=p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
    return verified[p]
def pf(n):
    d=2
    while d*d<=n:
        if n%d==0:
            yield d
            while n%d==0:n//=d
        d+=1
    if n>1:yield n
def order_ok(p,e):
    return pow(2,e,p)==pow(3,e,p)==1 and all(not(pow(2,e//d,p)==pow(3,e//d,p)==1) for d in pf(e))
out=[]
for row in data:
    l=row['L'];ps=dict(groups[l]);qS=sum((Fraction(1,e) for e in ps.values()),Fraction())
    need(len(ps)==row['known_primes'] and qS==Fraction(row['qS']),'known count/charge mismatch')
    residual=1
    for x in row['unknown_bins']:
        p,e=int(x['prime_power_product']),x['e']
        need(x['cap']==1 and p>22000000 and p not in ps,'residual range/unique')
        ps[p]=e;residual*=p
    need(residual==int(row['residual_global']),'residual product mismatch')
    charge=sum((Fraction(1,e) for e in ps.values()),Fraction())
    need(charge==Fraction(row['qTot']) and charge<1,'charge mismatch')
    product=1;prime_powers=[]
    for p,e in sorted(ps.items()):
        need(prime(p) and order_ok(p,e),f'uncertified p/order {p} {e}')
        pk=p;k=1
        need(pow(2,l,pk)==pow(3,l,pk)==1,'candidate p not in G')
        while pow(2,l,pk*p)==pow(3,l,pk*p)==1:
            pk*=p;k+=1
        product*=pk;prime_powers.append([p,e,k])
    need(product.bit_length()==row['G_bits'],'candidate product vs independent G bits')
    out.append(dict(L=l,product=str(product),G_bits=product.bit_length(),qTot=str(charge),prime_powers=prime_powers))
total=sum(len(r['prime_powers']) for r in out)
need(total==6081,'total support occurrence count')
output={'periods_verified':len(out),'support_occurrences':total,'distinct_primes':len(verified),
        'total_valuation_exponent':sum(k for r in out for p,e,k in r['prime_powers']),
        'max_valuation':max(k for r in out for p,e,k in r['prime_powers']),
        'bit_length_source':'pinned W78 independent full GMP raw rows','all_charge_matches':True,
        'scope':'all85 public finite periods, product exact conditional on independently computed G_bits','rows':out}
(work/'exact_support_certificate.json').write_text(json.dumps(output,separators=(',',':'))+'\n')
print(json.dumps({k:v for k,v in output.items() if k!='rows'},sort_keys=True))
