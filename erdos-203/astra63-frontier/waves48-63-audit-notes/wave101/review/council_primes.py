import sys,json,math,hashlib
from pathlib import Path
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/w101')
c=base/'input/w101_ge100_open397_certificates.json'
proof=json.loads((base/'audit/prime/lucas_proofs.json').read_text())
def require(b,x):
    if not b: raise ValueError(x)
require(hashlib.sha256(c.read_bytes()).hexdigest()==proof['input_sha256'],'input hash')
nodes=proof['nodes']; known={}; count=0
for pstr in sorted(nodes,key=int):
    p=int(pstr); rec=nodes[pstr]; fac=rec['factors']; a=rec['witness']
    require(str(p)==pstr and p>=2 and type(a) is int and 1<=a<p,p)
    if p==2:
        require(not fac and a==1,p)
    else:
        require(1<a<p and all(type(q) is int and type(v) is int and q in known and 0<q<p and v>=1 for q,v in fac),p)
        require(len({q for q,v in fac})==len(fac) and math.prod(q**v for q,v in fac)==p-1,p)
        require(pow(a,p-1,p)==1,p)
        for q,v in fac:
            require(math.gcd(pow(a,(p-1)//q,p)-1,p)==1,(p,q))
            count+=1
    known[p]=True
rows=json.loads(c.read_text())['certificates']; seenL=set(); primes=set(); valuations=0
for r in rows:
    L=r['L']; fac=r['factors']; require(type(L)is int and L>0 and L not in seenL,L)
    seenL.add(L); seen=set(); product=1
    for p,v in fac:
        require(type(p)is int and p>3 and p in known and p not in seen and type(v)is int and v>=1,(p,v))
        seen.add(p);primes.add(p);pv=p**v;product*=pv
        require(pow(2,L,pv)==1 and pow(3,L,pv)==1,(L,p,v))
        require(pow(2,L,pv*p)!=1 or pow(3,L,pv*p)!=1,(L,p,v))
        valuations+=1
    require(len(seen)==r['prime_count'] and max(seen)==r['max_prime'] and max(seen).bit_length()==r['max_prime_bits'] and product.bit_length()==r['gcd_bit_length'],L)
require(len(primes)==8426 and len(rows)==397 and len(nodes)==8429 and valuations==34258,'aggregate')
print(json.dumps(dict(status='PASS',certificate_nodes=len(nodes),witness_gcd_checks=count,registered_primes=len(primes),exact_valuations=valuations,periods=len(rows),max_prime=max(primes)),indent=2))
