import sys,math,json,hashlib, pathlib
from fractions import Fraction
sys.path.insert(0,sys.argv[1] if len(sys.argv)>1 else '.')
import w98_m1_arithmetic_freeze as m
limit=400000
sieve=bytearray(b'\1')*(limit+1); sieve[:2]=b'\0\0'
for p in range(2,math.isqrt(limit)+1):
 if sieve[p]: sieve[p*p::p]=b'\0'*(((limit-p*p)//p)+1)
ps=[p for p,v in enumerate(sieve) if v]
def expect(L):
 a=(1<<L)-1; g=math.gcd(a,3**L-1); g2=math.gcd(a,(pow(3,L,a)-1)%a)
 if g!=g2: raise RuntimeError('GCD disagreement')
 r=g; rows=[]
 for p in ps:
  if r==1: break
  if r%p==0:
   v=0
   while r%p==0:r//=p;v+=1
   def order(b):
    x=1
    for j in range(1,p):
     x=x*b%p
     if x==1:return j
    raise ValueError('no order')
   o2,o3=order(2),order(3)
   rows.append(dict(p=p,valuation=v,ord2=o2,ord3=o3,joint_order=math.lcm(o2,o3)))
 if r!=1:return None
 canon=json.dumps(rows,sort_keys=True,separators=(',',':')).encode()
 return dict(period=L,gcd_bit_length=g.bit_length(),g_sha256=hashlib.sha256(str(g).encode()).hexdigest(),prime_count=len(rows),prime_records=rows,sum_inv_pm1=str(sum((Fraction(1,r['p']-1) for r in rows),Fraction(0))),sum_inv_lcm=str(sum((Fraction(1,r['joint_order']) for r in rows),Fraction(0))),table_sha256=hashlib.sha256(canon).hexdigest())
results={}; skipped=[]; errors=[]; total=0
for L in [*range(1,121),55440,65520]:
 e=expect(L)
 if e is None: skipped.append(L);continue
 total+=len(e['prime_records'])
 try:
  actual=m.build_frozen_arithmetic(L)
  if actual!=e: errors.append([L,'metadata mismatch'])
 except Exception as ex:errors.append([L,type(ex).__name__,str(ex)])
 results[L]=dict(gcd=e['gcd_bit_length'],prime_count=e['prime_count'],table_sha=e['table_sha256'],g_sha=e['g_sha256'],sum_inv_pm1=e['sum_inv_pm1'],sum_inv_lcm=e['sum_inv_lcm'])
print(json.dumps(dict(periods_checked=len(results),records_checked=total,skipped_unfactored=skipped,errors=errors,results=results),indent=2))
