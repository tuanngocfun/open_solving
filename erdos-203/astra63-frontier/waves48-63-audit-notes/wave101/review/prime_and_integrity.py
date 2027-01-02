import json,hashlib,math,collections,sys,pathlib
p=pathlib.Path(sys.argv[1]); m=json.loads((p/'MANIFEST_SHA256.json').read_text()); rows=json.loads((p/'w101_ge100_open397_certificates.json').read_text())['certificates']; checks={}
for f,d in m['files'].items():
 b=(p/f).read_bytes();checks[f]=(len(b)==d['bytes'] and hashlib.sha256(b).hexdigest()==d['sha256'])
if not all(checks.values()) or len(checks)!=10:raise ValueError('manifest')
ps=sorted({q for c in rows for q,v in c['factors']}); n=math.isqrt(max(ps)); s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
for i in range(2,math.isqrt(n)+1):
 if s[i]:s[i*i::i]=b'\0'*((n-i*i)//i+1)
small=[i for i in range(2,n+1) if s[i]]; divisions=0
for q in ps:
 if type(q) is not int or q<2:raise ValueError(q)
 for d in small:
  if d*d>q:break
  divisions+=1
  if q%d==0:raise ValueError((q,d))
for c in rows:
 L=c['L']; factors=c['factors'];prod=1;seen=set()
 for q,v in factors:
  if type(v) is not int or v<1 or q in seen:raise ValueError((L,q,v))
  seen.add(q);pv=q**v;prod*=pv
  if pow(2,L,pv)!=1 or pow(3,L,pv)!=1 or (pow(2,L,pv*q)==1 and pow(3,L,pv*q)==1):raise ValueError((L,q,v))
 if prod.bit_length()!=c['gcd_bit_length'] or len(seen)!=c['prime_count'] or max(seen)!=c['max_prime'] or max(seen).bit_length()!=c['max_prime_bits']:raise ValueError(L)
print(json.dumps(dict(status='PASS',manifest=checks,distinct_primes=len(ps),max_prime=max(ps),sieve_limit=n,trial_divisions=divisions,factor_incidences=sum(len(c['factors']) for c in rows),valuation_rows=len(rows),margin_min=min(c['margin'] for c in rows),margin_max=max(c['margin'] for c in rows),configs={str(k):v for k,v in collections.Counter((c['width'],c['n']) for c in rows).items()}),indent=2))
