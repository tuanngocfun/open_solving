import json,math
from fractions import Fraction
from pathlib import Path
base=Path('/tmp/w106/input/data')
prior=Path('/tmp/w106/repo/erdos-203/combined-screen/data/order35000_pool.txt')
def require(x,msg):
 if not x: raise ValueError(msg)
def factors(n):
 out=[]
 for d in range(2,math.isqrt(n)+1):
  if n%d==0:
   out.append(d)
   while n%d==0:n//=d
   if n==1:break
 if n>1:out.append(n)
 return out
def prime(p):
 return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
S={}
for n in (10000,20000,35000):
 d=json.loads((base/f'census_{n}.json').read_text())
 rows=[tuple(x) for x in d['support']]
 require(d['cap']==n and d['prime_count']==len(rows) and len({p for p,e in rows})==len(rows),'metadata/duplicate')
 require(all(type(p) is int and type(e) is int and p>3 and 1<=e<=n for p,e in rows),'types')
 S[n]=set(rows)
require(all(S[n]=={(p,e) for p,e in S[35000] if e<=n} for n in (10000,20000)),'nested mismatch')
require(S[35000]=={tuple(map(int,l.split())) for l in prior.read_text().splitlines()},'repo mismatch')
for p,e in S[35000]:
 require(prime(p) and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//q,p)!=1 or pow(3,e//q,p)!=1 for q in factors(e)),(p,e))
out=dict(counts={str(n):len(s) for n,s in S.items()},repo_equal=True,pmax=max(p for p,e in S[35000]),checked_orders=len(S[35000]),density={})
for lo,hi in ((1350,10000),(10000,35000)):
 s=[(p,e) for p,e in S[35000] if lo<e<=hi]
 a=sum(Fraction(math.gcd(e,36),e) for p,e in s)
 b=sum(Fraction(math.gcd(e,36),e) for p,e in s if math.gcd(e,36) in (12,18,36))
 out['density'][f'{lo}_{hi}']=dict(rows=len(s),sum=str(a),heavy=str(b),share=str(b/a),pct=round(float(100*b/a),6))
Path('pool.tsv').write_text(''.join(f'{p} {e}\n' for p,e in sorted(S[35000])))
print(json.dumps(out,indent=2,sort_keys=True))
