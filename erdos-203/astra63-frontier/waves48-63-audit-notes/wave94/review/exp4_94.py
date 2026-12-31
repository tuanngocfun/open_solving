"""Independent W94 Exp4 oracle. python -B exp4_94.py SOURCE_DIR W93_REVIEW_DIR"""
import importlib.util
import json
import math
from fractions import Fraction
from pathlib import Path
import re
import sys
import types
src = Path(sys.argv[1]) / 'w94_exp4_perfect_power_55440_65520.py'
w93 = Path(sys.argv[2])
raw = src.read_text()
def load(code):
    m=types.ModuleType("subject")
    exec(compile(code,str(src),"exec"),m.__dict__)
    return m
m=load(raw)
def require(x):
    if not x: raise ValueError("oracle mismatch")
def prime(p):
    return p>1 and all(p%d for d in range(2,math.isqrt(p)+1))
def powers(c,k):
    return c in {i**k for i in range(-abs(c)-1,abs(c)+2)}
def capelli(d,c):
    a=-c
    return c==0 or any(prime(k) and d%k==0 and powers(a,k) for k in range(2,d+1)) or (d%4==0 and c>0 and c%4==0 and powers(c//4,4))
def oracle_order(base,p):
    return next(k for k in range(1,p) if pow(base,k,p)==1)
counter=0
for d in range(2,23):
    for c in range(-55,56):
        require(m.classify_binomial_reducibility(d,c)["reducible"] == capelli(d,c))
        counter+=1
print("CAPELLI_ORACLE",counter,"PASS")
counter=0
for p in range(2,101):
  if prime(p):
   for b in range(-p,p):
    if b%p:
      require(m.multiplicative_order_exact(b,p)==oracle_order(b,p))
      counter+=1
print("ORDER_ORACLE",counter,"PASS")
counter=0
for n in range(-130,131):
 for k in range(1,12):
    r=m.integer_kth_root(n,k)
    expected=next((i for i in range(-abs(n)-1,abs(n)+2) if i**k==n and (i>=0 or k%2)),None)
    require(r==expected); counter+=1
print("ROOT_ORACLE",counter,"PASS")
rejects=0
for f,args in [(m.multiplicative_order_exact, (0,7)),(m.multiplicative_order_exact,(5,5)),(m.multiplicative_order_exact,(2,9)),(m.prime_factors_exact,(0,)),(m.prime_factors_exact,(-2,)),(m.prime_factors_exact,(True,)),(m.integer_kth_root,(1,0)),(m.integer_kth_root,(True,2)),(m.integer_kth_root,(8,False))]:
 try: f(*args)
 except ValueError: rejects+=1
 else: raise RuntimeError((f,args))
print("HELPER_REJECTS",rejects,"PASS")
for label, period in [(k,int(k.split('_')[0])) for k in m.BENCHMARK_PRIME_SETS]:
    P=m.BENCHMARK_PRIME_SETS[label]
    true=sorted({p for p in P if period%math.lcm(oracle_order(2,p),oracle_order(3,p))==0})
    v=m.diagnose_period_partial_sum(period,P)
    require(v["dividing_primes"]==true and Fraction(v["partial_sum_1_over_pm1"])==sum((Fraction(1,p-1) for p in true),Fraction()) and v["period_closed"] is False and v["bounded_scan_only"] is True and v["proof_certified"] is False)
    print("PARTIAL",label,v["num_dividing_primes"],v["partial_sum_1_over_pm1"],"JOINT",sum((Fraction(1,math.lcm(oracle_order(2,p),oracle_order(3,p))) for p in true),Fraction()))
# Recompute from actual complete factor lists, trial division primality, divisors of L for orders.
claims = re.findall(r'^COMPLETE_GCD (\d+) (\d+) (\d+) (\S+) (\S+) [^\n]+\nFACTORS (\{[^\n]+\})$',(w93/'power.log').read_text(),re.M)
for l,bits,n,pm,j,jf in claims:
    L=int(l); F={int(p):e for p,e in json.loads(jf).items()}
    G=math.gcd((1<<L)-1,3**L-1)
    require(len(F)==int(n) and G.bit_length()==int(bits))
    require(all(prime(p) and type(e) is int and e>0 for p,e in F.items()) and math.prod(p**e for p,e in F.items())==G)
    divisors=sorted({d for t in range(1,math.isqrt(L)+1) if L%t==0 for d in (t,L//t)})
    orders={p:next(d for d in divisors if pow(2,d,p)==1 and pow(3,d,p)==1) for p in F}
    joint=sum((Fraction(1,e) for e in orders.values()),Fraction())
    pm_sum=sum((Fraction(1,p-1) for p in F),Fraction())
    require(joint==Fraction(j) and pm_sum==Fraction(pm))
    v=m.diagnose_period_partial_sum(L,list(F))
    require(v["num_dividing_primes"]==len(F) and Fraction(v["partial_sum_1_over_pm1"])==pm_sum and v["sum_classification"]=="PARTIAL_SUM_EXCEEDS_ONE")
    print("COMPLETE",L,G.bit_length(),len(F),pm_sum,joint,"PASS")
# Mutation controls: actually execute each mutant's selftest; no repository edits.
mutations=[
 ("odd positive disabled","if a_pos is not None:","if a_pos is not None and constant_c < 0:",False),
 ("Sophie Germain disabled","if degree_d % 4 == 0 and constant_c > 0 and constant_c % 4 == 0:","if False:",False),
 ("partial mislabeled closed",'"period_closed": False','"period_closed": True',False),
 ("all class labels BELOW","sum_class = \"PARTIAL_SUM_EXCEEDS_ONE\"","sum_class = \"PARTIAL_SUM_BELOW_ONE\"",True),
 ("always label bounded_scan false",'"bounded_scan_only": True','"bounded_scan_only": False',True),
 ("negative odd disabled","if a_pos is not None:","if a_pos is not None and constant_c > 0:",True),
 ("even squares disabled","if constant_c < 0:","if False:",True),
]
for tag,old,new,expect_pass in mutations:
    count=raw.count(old); require(count==1)
    mutant=load(raw.replace(old,new))
    result=mutant.run_selftest()
    survived=result["status"]=="PASS"
    require(survived==expect_pass)
    print("MUTATION",tag,"SURVIVED" if survived else "KILLED",result["errors"])
# Explicit full sum labeling expected regardless input completeness.
print("SOURCE_SELFTEST",m.run_selftest()["status"])
