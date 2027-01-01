import hashlib,json,math,sys
from pathlib import Path
f=Path(sys.argv[1])
s=f.read_bytes()
e=s.index(b'end W102FanBound')+len(b'end W102FanBound\n')
def order(x,p):
 for j in range(1,p):
  if pow(x,j,p)==1:
   return j
 raise ValueError("not invertible")
def primepowers(v):
 r=[]
 for p in range(2,math.isqrt(v)+1):
  if p*p>v: break
  if v%p==0:
   k=0
   while v%p==0:
    k+=1;v//=p
   r.append((p,k))
 if v>1:r.append((v,1))
 return r
def fan(p,grid):
 return max(sum((2**a*3**b*r+1)%p==0 for a,b in grid) for r in range(p))
grid=[(a,b) for a in range(4) for b in range(4)]
positive_grid=[(a+1,b+1) for a,b in grid]
pools=[[5,7,13],[5,7,11,13,31,41,61],[5,7,11,13,31,61]]
results=[]
for L,pool in zip([12,60,60],pools):
 g=math.gcd(2**L-1,3**L-1)
 pp=primepowers(g);true_set={p for p,v in pp}
 if not true_set<=set(pool):
  raise ValueError("incomplete pool")
 vals={p:fan(p,grid) for p in pool}
 shifted={p:fan(p,positive_grid) for p in pool}
 if vals!=shifted:
  raise ValueError("translation mismatch")
 if sum(vals.values())>=16:
  raise ValueError("not strict")
 results.append(dict(L=L,pool=pool,gcd=g,factors=pp,extra=sorted(set(pool)-true_set),fan=vals,shifted_fan=shifted,total=sum(vals.values()),orders={p:[order(2,p),order(3,p)] for p in pool}))
print(json.dumps(dict(input_sha256=hashlib.sha256(s).hexdigest(),prefix_sha256=hashlib.sha256(s[:e]).hexdigest(),results=results),indent=2))
