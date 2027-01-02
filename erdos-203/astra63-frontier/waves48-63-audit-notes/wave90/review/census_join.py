#!/usr/bin/env python3
"""Cross-check all supplied Wave 90 known primes against a regenerated public census."""
import argparse
from collections import defaultdict
from pathlib import Path
import hashlib
from math import isqrt
import json

def require(condition,message):
    if not condition:
        raise ValueError(message)

def factors(n):
    result=[]
    q=2
    while q*q<=n:
        if n%q==0:
            result.append(q)
            while n%q==0:n//=q
        q=3 if q==2 else q+2
    if n>1:result.append(n)
    return result

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--cert',type=Path,required=True)
    a.add_argument('--census',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    args=a.parse_args()
    rows=json.loads(args.cert.read_text())['rows']
    pids={row['L'] for row in rows}
    require(len(rows)==45 and len(pids)==45, 'wrong/duplicate cert periods')
    census_raw=args.census.read_bytes()
    digest=hashlib.sha256(census_raw).hexdigest()
    require(digest=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','unexpected census bytes')
    census=defaultdict(dict)
    for line in census_raw.decode().splitlines():
        L,p,e=map(int,line.split())
        require(5<=p<=22000000 and e>0 and L%e==0,'census invalid')
        require(p not in census[L], f'census duplicate {(L,p)}')
        census[L][p]=e
    require(len(census)==557 and sum(map(len,census.values()))==49240,'census count')
    require(pids<=census.keys(),'cert id outside census')
    checked_primes=set()
    checked_orders=set()
    out=[]
    for row in sorted(rows,key=lambda x:x['L']):
        L=row['L']
        known={}
        for p,e,v in row['known']:
            require(p not in known,f'duplicate certificate {(L,p)}')
            require(p>=5 and p<=22000000 and e>0 and v>0, 'domain')
            if p not in checked_primes:
                require(factors(p)==[p],f'bad prime {p}')
                checked_primes.add(p)
            require((p-1)%e==0 and L%e==0,'order divisibility')
            if (p,e) not in checked_orders:
                require(pow(2,e,p)==pow(3,e,p)==1, f'order upper {p,e}')
                require(all(not(pow(2,e//q,p)==pow(3,e//q,p)==1) for q in factors(e)),f'order minimality {p,e}')
                checked_orders.add((p,e))
            require(pow(2,L,p**v)==pow(3,L,p**v)==1, f'valuation lower {L,p,v}')
            require(not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),f'valuation exact {L,p,v}')
            known[p]=e
        require(len(known)==row['known_count'] and known==census[L],
                f'coverage mismatch {L}: absent={sorted(set(census[L])-set(known))}, extra={sorted(set(known)-set(census[L]))}, wrong order={sorted(p for p in known.keys()&census[L].keys() if known[p]!=census[L][p])}')
        out.append({'L':L,'status':'PASS','known_incidences':len(known),'missing':0,'extra':0,'order_mismatches':0,'exact_valuations_verified':len(known)})
    result={'status':'PASS','census_sha256':digest,'census_total_periods':len(census),'census_total_incidences':sum(map(len,census.values())),'verified_periods':len(out),'checked_prime_incidences':sum(x['known_incidences'] for x in out),'distinct_primes':len(checked_primes),'distinct_prime_order_pairs':len(checked_orders),'exact_valuations_verified':sum(x['exact_valuations_verified'] for x in out),'rows':out}
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='rows'})
if __name__=='__main__':main()
