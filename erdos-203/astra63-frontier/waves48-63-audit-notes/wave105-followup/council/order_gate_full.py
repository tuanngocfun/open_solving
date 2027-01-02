#!/usr/bin/env python3
"""Independent odd-only sieve and smallest exponent among sorted divisors."""
import fractions, hashlib, json, math, pathlib, sys
L=1057002999212160000
Q=5000000
P=pathlib.Path(sys.argv[1])
odd=bytearray(b'\1')*((Q+1)//2)
odd[0]=0
for p in range(3,math.isqrt(Q)+1,2):
    if odd[p//2]:
        i=p*p//2
        odd[i::p]=b'\0'*((len(odd)-1-i)//p+1)
def order(b,p):
    d0=math.gcd(L,p-1)
    ds=set()
    for d in range(1,math.isqrt(d0)+1):
        if d0%d==0:
            ds.add(d);ds.add(d0//d)
    for d in sorted(ds):
        if pow(b,d,p)==1:
            return d
    raise RuntimeError('no order')
rows=[]; tested=0
for i,v in enumerate(odd):
    p=2*i+1
    if not v or p<5:continue
    tested+=1
    if pow(2,L,p)==pow(3,L,p)==1:
        a,b=order(2,p),order(3,p)
        rows.append((p,a,b,math.lcm(a,b)))
raw=("prime\tord2\tord3\tjoint_order\n"+"".join("\t".join(map(str,r))+"\n" for r in rows)).encode()
if raw!=P.read_bytes():raise RuntimeError('5M input mismatch')
print(json.dumps({'tested_primes_ge5':tested,'rows':len(rows),'sha256':hashlib.sha256(raw).hexdigest(),'sum':str(sum((fractions.Fraction(1,e) for p,a,b,e in rows),fractions.Fraction()))},sort_keys=True))
