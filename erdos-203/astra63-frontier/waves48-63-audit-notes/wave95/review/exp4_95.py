"""Independent W95 Exp4 audit. python -BO exp4_95.py W95_SOURCE_DIR W93_REVIEW_DIR"""
import math, json, re, sys, types
from fractions import Fraction
from pathlib import Path
src=Path(sys.argv[1])/'w95_exp4_perfect_power_55440_65520.py'
w93=Path(sys.argv[2])
raw=src.read_text()
def load(code):
    m=types.ModuleType('subject')
    exec(compile(code,str(src),'exec'),m.__dict__)
    return m
def require(b,msg='oracle mismatch'):
    if not b: raise RuntimeError(msg)
m=load(raw)
def prime(p):
    return p>1 and all(p%d for d in range(2,math.isqrt(p)+1))
def powers(c,k):
    return c in {i**k for i in range(-abs(c)-1,abs(c)+2)}
def oracle_capelli(n,c):
    return c==0 or any(prime(k) and n%k==0 and powers(-c,k) for k in range(2,n+1)) or (n%4==0 and c>0 and c%4==0 and powers(c//4,4))
nc=0
for n in range(2,23):
    for c in range(-55,56):
        require(m.classify_capelli_binomial(n,c).startswith('CAPELLI_REDUCIBLE')==oracle_capelli(n,c))
        nc+=1
print('CAPELLI_ORACLE',nc,'PASS')
nr=0
for n in range(-130,131):
    for k in range(1,12):
        require(m.is_exact_kth_power(n,k)==powers(n,k))
        nr+=1
print('ROOT_ORACLE',nr,'PASS')
np=0
for p in range(-10,10001):
    require(m.is_prime_exact(p)==prime(p));np+=1
print('PRIME_ORACLE',np,'PASS')
claims=re.findall(r'^COMPLETE_GCD (\d+) (\d+) (\d+) (\S+) (\S+) [^\n]+\nFACTORS (\{[^\n]+\})$',(w93/'power.log').read_text(),re.M)
require(len(claims)==2)
for l,bits,n,pm,j,jf in claims:
    L=int(l); F={int(p):e for p,e in json.loads(jf).items()}
    G=math.gcd((1<<L)-1,3**L-1)
    require(len(F)==int(n) and G.bit_length()==int(bits))
    require(all(prime(p) and type(e) is int and e>0 for p,e in F.items()) and math.prod(p**e for p,e in F.items())==G)
    # Joint order oracle uses repeated single-base multiplication, then lcm.
    def order(base,p):
        v=1
        for e in range(1,p):
            v=v*base%p
            if v==1:return e
        raise RuntimeError('nonunit')
    orders={p:math.lcm(order(2,p),order(3,p)) for p in F}
    require(all(L%e==0 for e in orders.values()))
    joint=sum((Fraction(1,e) for e in orders.values()),Fraction())
    pm_sum=sum((Fraction(1,p-1) for p in F),Fraction())
    require(joint==Fraction(j) and pm_sum==Fraction(pm))
    bb,rem,pool=m.factor_joint_gcd_exact(L)
    require(bb==G.bit_length() and rem==1 and len(pool)==len(F) and dict(pool)==orders)
    v=m.inspect_period(L)
    require(v['passed'] and v['prime_count']==len(F) and v['sum_pm1']==str(pm_sum) and v['sum_ep']==str(joint) and v['period_closed'] is False and v['proof_certified'] is False and v['bounded_scan_only'] is True)
    print('COMPLETE',L,G.bit_length(),len(F),pm_sum,joint,'PASS')
base=m.run_selftest();require(base['all_passed'])
print('SOURCE_SELFTEST',base['case_count'],'PASS')
mutations=[
 ('EXCEEDS misclassified','return "PARTIAL_SUM_EXCEEDS_ONE"','return "PARTIAL_SUM_BELOW_ONE"',False),
 ('EQUAL misclassified','return "PARTIAL_SUM_EXACTLY_ONE"','return "PARTIAL_SUM_BELOW_ONE"',False),
 ('bounded scan false','"bounded_scan_only": True,','"bounded_scan_only": False,',False),
 ('negative odd disabled','if is_exact_kth_power(-const_c, p):','if const_c > 0 and is_exact_kth_power(-const_c, p):',False),
 ('even square disabled','if is_exact_kth_power(-const_c, p):','if p != 2 and is_exact_kth_power(-const_c, p):',False),
 ('odd positive disabled','if is_exact_kth_power(-const_c, p):','if const_c < 0 and is_exact_kth_power(-const_c, p):',False),
 ('Sophie Germain disabled','if (deg_n % 4) == 0 and const_c > 0 and (const_c % 4) == 0:','if False:',False),
 ('partial count fabricated','("55440_base", 16,','("55440_base", 999,',True),
 ('partial weights fabricated same class','Fraction(6673, 6930)','Fraction(1, 7)',True),
 ('partial label fabricated','("55440_base",','("99999_garbage",',True),
]
for tag,old,new,expected in mutations:
    require(old in raw,tag)
    result=load(raw.replace(old,new)).run_selftest()
    survived=result['all_passed'];require(survived==expected,tag)
    print('MUTATION',tag,'SURVIVED' if survived else 'KILLED',result['errors'])
# Cross-check benchmark constants against W94 independently executed receipt.
w94_log=w93.parent.parent/'wave94'/'review'/'exp4_94.log'
recorded={label:(int(n),Fraction(p),Fraction(j)) for label,n,p,j in re.findall(r'^PARTIAL (\S+) (\d+) (\S+) JOINT (\S+)$',w94_log.read_text(),re.M)}
require(len(recorded)==4)
for label,n,p,pc,j,jc in m.PARTIAL_BENCHMARKS:
    require(recorded[label]==(n,p,j))
    require(m.classify_partial_sum(p)==pc and m.classify_partial_sum(j)==jc)
print('PARTIAL_BENCHMARKS_RECEIPT_MATCH',len(recorded),'PASS, not raw-prime replay')
