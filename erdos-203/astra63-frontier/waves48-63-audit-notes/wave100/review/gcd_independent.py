#!/usr/bin/env python3
"""Independent deterministic reconstruction of W100 arithmetic for the two strict fan candidates."""
import argparse, hashlib, json, math, sys
from pathlib import Path
from fractions import Fraction

def require(x, msg):
    if not x: raise ValueError(msg)

def egcd(a,b):
    while b: a,b=b,a%b
    return abs(a)

def sieve(N):
    s=bytearray(b'\1')*(N+1);s[:2]=b'\0\0'
    for p in range(2,math.isqrt(N)+1):
        if s[p]: s[p*p:N+1:p]=b'\0'*((N-p*p)//p+1)
    return [i for i in range(2,N+1) if s[i]]

def independent_gcd(L):
    A=(1<<L)-1
    direct=math.gcd(A,3**L-1)
    modular=egcd(A,pow(3,L,A)-1)
    require(direct==modular, f'GCD mismatch L={L}')
    return direct

def order(base,p,L):
    value=base%p
    for i in range(1,L+1):
        if value==1:return i
        value=value*base%p
    raise ValueError(f'order did not terminate {base},{p},{L}')

def canonical(x):
    return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()

def sha(b):return hashlib.sha256(b).hexdigest()

def main(source):
    sys.path.insert(0,str(source))
    # Stock module is only used after all independent computations, for comparison.
    prime_list=sieve(332641)
    independently={}
    small=[independent_gcd(L) for L in range(1,201)]
    g1=[L for L,G in enumerate(small,1) if G==1]
    for L in [55440,65520]:
        G=independent_gcd(L)
        rem=G; rows=[]
        # The cap is not a factorization assumption: residual must equal exactly one.
        # Prime generation uses Eratosthenes; modular eligibility independently checked.
        for p in prime_list:
            if G%p!=0:continue
            require(p>3 and pow(2,L,p)==pow(3,L,p)==1,'eligibility')
            exp=0
            while rem%p==0:
                rem//=p;exp+=1
            o2=order(2,p,L);o3=order(3,p,L)
            joint=math.lcm(o2,o3)
            require(L%joint==0 and (p-1)%joint==0,'joint order')
            rows.append(dict(p=p,valuation=exp,ord2=o2,ord3=o3,joint_order=joint))
        require(rem==1, f'incomplete exact GCD factorization L={L}, remainder={rem}')
        require(math.prod(r['p']**r['valuation'] for r in rows)==G,'product mismatch')
        a=sum((Fraction(1,r['p']-1) for r in rows),Fraction())
        b=sum((Fraction(1,r['joint_order']) for r in rows),Fraction())
        independently[L]={'schema_version':'w100_m1_arithmetic_receipt_v1','period':L,'gcd_bit_length':G.bit_length(),'g_sha256':sha(str(G).encode()),'prime_count':len(rows),'prime_records':rows,'sum_inv_pm1':str(a),'sum_inv_lcm':str(b),'table_sha256':sha(canonical(rows))}
        independently[L]['receipt_sha256']=sha(canonical(independently[L]))
    import w100_m1_arithmetic_freeze as stock
    require(len(g1)==89,'G=1 census')
    for L,G in enumerate(small,1):
        require(stock.gcd_2_3_exact(L)==G,f'stock small GCD L={L}')
    for L in g1:
        record=stock.build_frozen_arithmetic(L)
        expected={'schema_version':'w100_m1_arithmetic_receipt_v1','period':L,'gcd_bit_length':1,'g_sha256':sha(b'1'),'prime_count':0,'prime_records':[],'sum_inv_pm1':'0','sum_inv_lcm':'0','table_sha256':sha(b'[]')}
        expected['receipt_sha256']=sha(canonical(expected))
        require(record==expected,f'G=1 receipt L={L}')
    for L, rec in independently.items():require(stock.build_frozen_arithmetic(L)==rec,f'stock large receipt mismatch L={L}')
    invalid=[True,False,0,-1,1.25,'12',None,[]]
    for val in invalid:
        try:stock.gcd_2_3_exact(val)
        except ValueError:continue
        raise ValueError(f'invalid period accepted {val!r}')
    print(json.dumps({'status':'PASS','tested_gcd_periods':202,'g1_count':len(g1),'g1_periods':g1,'sieve_cap':332641,'sieve_prime_count':len(prime_list),'invalid_periods_rejected':len(invalid),'large_records':independently},sort_keys=True,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);args=ap.parse_args();main(args.source)
