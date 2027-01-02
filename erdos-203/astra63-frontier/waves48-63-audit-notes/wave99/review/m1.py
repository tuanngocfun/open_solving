"""Independent arithmetic audit of W99, no source modification.
Usage: python -B m1.py /path/to/w99/incoming
SymPy factorint is only a candidate generator; independent trial primality,
exact product and direct multiplicative iteration certify every factor/order.
"""
import argparse, hashlib, json, math, sys
from fractions import Fraction
from sympy import factorint

ap = argparse.ArgumentParser()
ap.add_argument('incoming')
args=ap.parse_args()
sys.path.insert(0,args.incoming)
import w99_m1_arithmetic_freeze as stock

def require(b,detail):
    if not b: raise RuntimeError(repr(detail))

def prime(p):
    return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))

def order(a,p):
    acc=1
    for d in range(1,p):
        acc=acc*a%p
        if acc==1:return d
    raise RuntimeError('order missing')

def sha(o):
    return hashlib.sha256(json.dumps(o,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()

def modular_gcd(L):
    a = 2**L-1
    return math.gcd(a, pow(3,L,a)-1)

def sieved_factors(L,g):
    n=332641
    mask=bytearray(b'\1')*(n+1)
    mask[:2]=b'\0\0'
    for p in range(2,math.isqrt(n)+1):
        if mask[p]:
            mask[p*p::p]=b'\0'*((n-p*p)//p+1)
    factors=[]
    rem=g
    for p in range(5,n+1):
        if mask[p] and pow(2,L,p)==1 and pow(3,L,p)==1:
            e=0
            while rem%p==0:
                rem//=p
                e+=1
            require(e>0,(L,p))
            factors.append((p,e))
    require(rem==1,('remaining factor',L,rem))
    return factors

stats={'status':'PASS','periods':0,'g1_count':0,'factor_rows':0,'independent_direct_modular_matches':0,'large':{},'invalid_periods_rejected':0}
for L in [*range(1,201),55440,65520]:
    g=math.gcd(2**L-1,3**L-1)
    require(g==modular_gcd(L)==stock.gcd_2_3_exact(L),(L,'gcd'))
    stats['independent_direct_modular_matches']+=1
    if L<201:
        fs=sorted((int(p),int(e)) for p,e in factorint(g).items())
    else:
        fs=sieved_factors(L,g)
    require(math.prod(p**e for p,e in fs)==g and all(prime(p) for p,e in fs),(L,'factorization'))
    rows=[]
    for p,e in fs:
        o2,o3=order(2,p),order(3,p)
        j=math.lcm(o2,o3)
        require(L%j==0,(L,p))
        rows.append(dict(p=p,valuation=e,ord2=o2,ord3=o3,joint_order=j))
    expected=dict(schema_version='w99_m1_arithmetic_receipt_v1',period=L,gcd_bit_length=g.bit_length(),g_sha256=hashlib.sha256(str(g).encode()).hexdigest(),prime_count=len(rows),prime_records=rows,sum_inv_pm1=str(sum((Fraction(1,p-1) for p,e in fs),Fraction())),sum_inv_lcm=str(sum((Fraction(1,r['joint_order']) for r in rows),Fraction())),table_sha256=sha(rows))
    expected['receipt_sha256']=sha(expected)
    actual=stock.build_frozen_arithmetic(L)
    require(expected==actual,(L,'receipt'))
    stats['periods']+=1
    stats['factor_rows']+=len(rows)
    stats['g1_count']+=(g==1)
    if L in (5,12,55440,65520): stats['large'][str(L)]={k:v for k,v in actual.items() if k!='prime_records'}
for L in [False,True,0,-1,1.0,12.5,'12',None]:
    try:stock.build_frozen_arithmetic(L)
    except ValueError:
        stats['invalid_periods_rejected']+=1
    else: raise RuntimeError(('accepted invalid L',L))
print(json.dumps(stats,sort_keys=True,indent=2))
