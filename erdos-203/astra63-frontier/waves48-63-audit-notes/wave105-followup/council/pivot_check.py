from pathlib import Path
from fractions import Fraction
import itertools,json,math
ROOT=Path(__file__).resolve().parent.parent
CAP=1350; M=60; PIVOT=23
ledger=json.loads((ROOT/'crt_math/ledger_2000.json').read_text())
def require(v,msg):
    if not v:raise ValueError(msg)
def prime(p):return p>1 and all(p%d for d in range(2,math.isqrt(p)+1))
def divisors(p):return [d for d in range(2,p+1) if p%d==0 and prime(d)]
pool={p:e for p,e in ledger['support'] if e<=CAP}
require(len(pool)==sum(e<=CAP for p,e in ledger['support']),'duplicate')
for p,e in pool.items():
    require(prime(p) and e>=1 and pow(2,e,p)==pow(3,e,p)==1 and all(pow(2,e//d,p)!=1 or pow(3,e//d,p)!=1 for d in divisors(e)),(p,e))
for k in range(1,CAP+1):
    n=math.gcd((1<<k)-1,3**k-1)
    for p,e in pool.items():
        require((n%p==0)==(k%e==0),(k,p,e))
        while n%p==0:n//=p
    require(n==1,('residual',k,n))
def power(e,q):
    n=1
    while e%q==0:n*=q;e//=q
    return n
rem=pool.copy();steps=[]
while rem:
    opt=[]
    for q in sorted(set().union(*(set(divisors(e)) for e in set(rem.values())))):
        affected=[p for p,e in rem.items() if e%q==0]
        mass=sum(Fraction(1,power(rem[p],q)) for p in affected)
        if mass<1:opt.append((len(affected),q,mass,affected))
    if not opt:break
    _,q,mass,affected=max(opt,key=lambda x:(x[0],x[1]))
    steps.append([q,str(mass),len(affected)])
    for p in affected:del rem[p]
P=math.lcm(*rem.values());require(P%M==0 and rem[PIVOT]==11 and math.gcd(M,11)==1,'pivot assumptions')
centers=[];leaves=[];counts={'coprime':0,'noncoprime':0}
for p,e in sorted(rem.items()):
    if p==PIVOT:continue
    d=math.gcd(e,M);t=e//d; a=pow(2,e//d,p); b=pow(3,e//d,p)
    aa=[pow(a,x,p) for x in range(M)];bb=[pow(b,y,p) for y in range(M)]
    fibers={}
    for i,j in itertools.product(range(M),repeat=2):
        r=aa[i]*bb[j]%p; fibers[r]=fibers.get(r,0)|(1<<(i*M+j))
    require(len(fibers)==d and sum(f.bit_count() for f in fibers.values())==M*M,('fiber',p))
    fs=list(fibers.values())
    if p in (5,7,11,13):require(e==d,('center',p));centers.append(fs+[0])
    else:
        coprime=math.gcd(t,11)==1
        counts['coprime' if coprime else 'noncoprime']+=1
        leaves.append((fs,d*(P//e)*(10 if coprime else 11)))
full=(1<<(M*M))-1; best=0; states=0
for fs in itertools.product(*centers):
    union=0
    for f in fs:union|=f
    residual=full^union
    n=union.bit_count()*P*11+residual.bit_count()*P
    for masks,w in leaves:n+=max((f&residual).bit_count() for f in masks)*w
    states+=1; best=max(best,n)
bound=Fraction(best,M*M*P*11)
result=dict(cap=CAP,complete_gcds=CAP,primes=len(pool),peel_steps=len(steps),residual=len(rem),period=P,pivot=23,pivot_order=11,pivot_d=1,states=states,leaf_counts=counts,bound=str(bound),margin=str(1-bound),strict=bound<1)
require(bound==Fraction(1102520570029,1142762100480),'bound mismatch')
print(json.dumps(result,indent=2))
