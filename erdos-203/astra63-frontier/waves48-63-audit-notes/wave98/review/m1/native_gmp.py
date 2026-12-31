import sys,math,hashlib,json,gmpy2
periods=list(range(1,121))+[55440,65520]
results=[]
for L in periods:
 a=gmpy2.mpz(2)**L-1;b=gmpy2.mpz(3)**L-1
 g=gmpy2.gcd(a,b);fold=gmpy2.gcd(a,(gmpy2.powmod(3,L,a)-1)%a)
 py=math.gcd((1<<L)-1,3**L-1)
 if g!=fold or g!=py:raise ValueError(L)
 results.append({'L':L,'gcd_bit_length':int(g).bit_length(),'gcd_sha256':hashlib.sha256(str(g).encode()).hexdigest()})
print(json.dumps({'gmpy2':gmpy2.version(),'gmp':gmpy2.mp_version(),'periods':len(results),'rows':results},indent=2))
