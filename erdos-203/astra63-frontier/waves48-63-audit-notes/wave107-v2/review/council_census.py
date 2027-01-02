import csv, json, math, pathlib, hashlib
P=pathlib.Path(__import__('sys').argv[1] if len(__import__('sys').argv)>1 else '/tmp/w107v2/input')
base=P/'track8_census_100k'
with (base/'track8_census_100k.tsv').open() as f: rows=[tuple(map(int,(r['d'],r['p'],r['multiplicity']))) for r in csv.DictReader(f,delimiter='\t')]
def need(x,msg):
 if not x: raise ValueError(msg)
# Sieve primes once, independently tests candidate primality by exhaustively checking all prime divisors.
lim=math.isqrt(max(p for _,p,_ in rows))
sp=bytearray(b'\1')*(lim+1);sp[:2]=b'\0\0'
for i in range(2,math.isqrt(lim)+1):
 if sp[i]: sp[i*i::i]=b'\0'*((lim-i*i)//i+1)
pr=[i for i,b in enumerate(sp) if b]
def prime(n): return n>=2 and all(n%q for q in pr if q*q<=n)
def factor(n):
 out=[]; k=n
 for q in pr:
  if q*q>k:break
  if k%q==0:
   out.append(q)
   while k%q==0:k//=q
 if k>1:out.append(k)
 return out
def val(n,p):
 k=0
 while n%p==0:k+=1;n//=p
 return k
seen=set()
for d,p,v in rows:
 need(p not in seen and 4<=d<=100000 and p>3 and prime(p) and type(v) is int and v>=1,'bad entry')
 seen.add(p)
 need(pow(2,d,p)==pow(3,d,p)==1,'order fails')
 for q in factor(d):
  need(pow(2,d//q,p)!=1 or pow(3,d//q,p)!=1,'nonminimum order')
 need(pow(2,d,p**v)==pow(3,d,p**v)==1 and (pow(2,d,p**(v+1))!=1 or pow(3,d,p**(v+1))!=1),'bad exact valuation')
print('distinct',len(seen),'prime/order/valuation pass; max prime',max(seen))
for cap in (35000,50000,60000,80000,100000):
 sub=[(d,p,v) for d,p,v in rows if d<=cap]
 pairs=sum(cap//d for d,p,v in sub)
 vals=sum((cap//d)*v+sum((cap//d)//(p**k) for k in range(1,1+cap.bit_length()) if p**k<=cap//d) for d,p,v in sub)
 print(cap,len(sub),max(p for d,p,v in sub),pairs,vals)
# Compare actual full GCD to reconstructed prime powers for exact selected period records.
for d in (1,106,3036,32760,45360,55440,73452,75600,88740,98280,100000):
 raw=math.gcd((1<<d)-1,3**d-1); proposed=1; prior=1; new=[]
 for e,p,v in rows:
  if d%e==0:
   f=p**(v+val(d//e,p)); proposed*=f
   if e<d:prior*=f
   else:new.append((p,v))
 need(raw==proposed,'exact gcd product differs')
 if d==88740:
  residual=raw//prior
  need(residual==1860411020004029131741 and residual.bit_length()==71,'71-bit cofactor differs')
  need(set(new)=={(88741,1),(177481,1),(443701,1),(266221,1)},'cofactor factors differ')
  print('71-bit explicit product',residual,sorted(new))
 print('exact period',d,'gcd bits',raw.bit_length(),'pre-new residual bits',(raw//prior).bit_length())
a={(p,d) for d,p,v in rows if d<=60000}
for f in [P/'track6_mod36_cap60000'/'order60000_pool.txt',P/'track7_cardinality1506'/'data'/'order60000_pool.txt']:
 b={tuple(map(int,l.split())) for l in f.read_text().splitlines()}
 need(a==b,'60k mismatch');print('exact 60k set matched',len(a),f.relative_to(P))
