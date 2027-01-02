#!/usr/bin/env python3
"""Independent complete p-1 factorization / Lucas witness proof for W101 primes."""
import sys,json,math,pathlib,hashlib,time
src=pathlib.Path(sys.argv[1]); rows=json.loads(src.read_text())['certificates']; start=time.monotonic()
ps=sorted({q for row in rows for q,v in row['factors']}); limit=math.isqrt(max(ps));
# Trial-divisor table is used to factor p-1, not to test submitted p.
sieve=bytearray(b'\x01')*(limit+1);sieve[:2]=b'\x00\x00'
for d in range(2,math.isqrt(limit)+1):
 if sieve[d]:sieve[d*d::d]=b'\x00'*((limit-d*d)//d+1)
divisors=[d for d in range(2,limit+1) if sieve[d]]
proof={2:{'witness':1,'factors':[]}}
def fact(n):
 out=[]
 for d in divisors:
  if d*d>n:break
  if n%d==0:
   e=0
   while n%d==0:n//=d;e+=1
   out.append((d,e))
 if n>1:out.append((n,1))
 return out
def certify(p):
 if type(p) is not int or p<2:raise ValueError(p)
 if p in proof:return
 fs=fact(p-1)
 if math.prod(q**e for q,e in fs)!=p-1:raise ValueError((p,'factor product'))
 for q,e in fs:certify(q)
 for a in range(2,min(p,1000)):
  if pow(a,p-1,p)==1 and all(math.gcd(pow(a,(p-1)//q,p)-1,p)==1 for q,e in fs):
   proof[p]={'witness':a,'factors':fs};return
 raise ValueError((p,'no Lucas witness searched'))
for p in ps:certify(p)
num=0
for row in rows:
 L=row['L']; seen=set(); prod=1
 if type(L) is not int or L<=0:raise ValueError(L)
 for q,v in row['factors']:
  if type(q) is not int or type(v) is not int or q in seen or v<1:raise ValueError((L,q,v))
  seen.add(q); pv=q**v;prod*=pv;num+=1
  if pow(2,L,pv)!=1 or pow(3,L,pv)!=1 or (pow(2,L,pv*q)==1 and pow(3,L,pv*q)==1):raise ValueError((L,q,v,'valuation'))
 if len(seen)!=row['prime_count'] or max(seen)!=row['max_prime'] or max(seen).bit_length()!=row['max_prime_bits'] or prod.bit_length()!=row['gcd_bit_length']:raise ValueError(L)
result=dict(status='PASS',input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),rows=len(rows),prime_count=len(ps),valuation_incidences=num,largest_prime=max(ps),certificate_nodes=len(proof),largest_witness=max(v['witness'] for v in proof.values()),elapsed_s=round(time.monotonic()-start,3),nodes={str(p):proof[p] for p in sorted(proof)})
print(json.dumps(result,indent=2))
