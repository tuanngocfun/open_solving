from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
raw=Path("schedule.tsv").read_bytes()
assert sha256(raw).hexdigest()=="e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f"
sch=dict(tuple(map(int,r.split())) for r in raw.splitlines())
N=65536
pmax=24*N+1
prime=bytearray(b'\1')*(pmax+1); prime[0]=prime[1]=0
for p in range(2,isqrt(pmax)+1):
    if prime[p]:prime[p*p::p]=b'\0'*len(prime[p*p::p])
def fac(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    return out+[n] if n>1 else out
def cap(r):
    return F(100,100-sch.get(r,30))*(F(r,r-1) if r in (7,11,23) else 1)
assert all(cap(q)**4<=q for q in sch)
assert F(10,7)**4<5
rows=[]
for n in range(1,N+1):
    e=12*n;p=24*n+1
    if not prime[p]:continue
    P=fac(e)
    if max(P)<19:continue
    if any(pow(g,e,p)!=1 for g in (2,3)) or any(all(pow(g,e//q,p)==1 for g in (2,3)) for q in P):continue
    # p=1489 has P+(e)=31; its special branch is inactive for every certified Q.
    k=F(3,4) if p in (1129,1489) or pow(2,e//2,p)!=pow(3,e//2,p) else F(15,16)
    w=F(3,4*e)*k
    for q in P:
        if q>=5:w*=cap(q)
    rows.append((w,p,n,max(P)))
rows.sort(reverse=True)
from check_deep_ledger import budgets
expected={31:163,37:122,41:74,43:45,47:33,53:16,59:7,61:2}
for Q,count in expected.items():
    s=budgets[Q]
    rr=[r for r in rows if r[3]>Q]
    w,p,n,q=rr[count-1]
    acc=sum(r[0] for r in rr[:count-1])
    assert 0 < s-acc <= w
    assert (16*w)**4*(N+1)**3>1
    print(Q,count,'budget',s,'margin',float(s-acc),'rank cap',p,w)
