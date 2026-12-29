import sys, json, math
from collections import Counter
from itertools import combinations
from functools import lru_cache
from sympy import Poly, Symbol, factorint, factor_list, GF, ZZ
from sympy.polys.galoistools import gf_gcd,gf_pow_mod,gf_sub
p=sys.argv[1]
d=json.load(open(p))
x=Symbol('m')
def require(a,msg):
    if not a: raise ValueError(msg)
@lru_cache(None)
def cert(n):
    if n<2:return False
    if n<2**64:
        if n in (2,3):return True
        if n%2==0:return False
        k=n-1;s=0
        while k%2==0:k//=2;s+=1
        for a in (2,325,9375,28178,450775,9780504,1795265022):
            a%=n
            if not a:continue
            z=pow(a,k,n)
            if z in (1,n-1):continue
            for _ in range(s-1):
                z=z*z%n
                if z==n-1:break
            else:return False
        return True
    fac=factorint(n-1)
    require(math.prod(int(p)**int(e) for p,e in fac.items())==n-1,'factor n-1 product')
    require(all(cert(int(p)) for p in fac),'recursive prime')
    for a in range(2,2000):
        if pow(a,n-1,n)==1 and all(math.gcd(pow(a,(n-1)//int(p),n)-1,n)==1 for p in fac):
            proof[str(n)]={'factors':{str(k):int(v) for k,v in fac.items()},'witness':a}
            return True
    return False
proof={}
def roots(poly,q):
    f=[int(c)%q for c in poly.all_coeffs()]
    while f and not f[0]: f.pop(0)
    require(bool(f),'primitive factor zero polynomial')
    if len(f)==1:return []
    g=gf_gcd(f,gf_sub(gf_pow_mod([1,0],q,f,q,ZZ),[1,0],q,ZZ),q,ZZ)
    if len(g)<=1:return []
    fs=factor_list(Poly.from_list(g,x,modulus=q))[1]
    require(all(f.degree()==1 and e==1 for f,e in fs),'split squarefree')
    rr=[(-int(f.TC())*pow(int(f.LC()),-1,q))%q for f,e in fs]
    require(len(rr)==len(g)-1,'root count')
    return [r for r in rr if r not in (0,1)]
def rank(A,q):
    a=[list(r) for r in A]; j=0
    for k in range(len(a[0])):
        i=next((i for i in range(j,len(a)) if a[i][k]%q),None)
        if i is None: continue
        a[j],a[i]=a[i],a[j]
        inv=pow(a[j][k]%q,-1,q); a[j]=[z*inv%q for z in a[j]]
        for i in range(j+1,len(a)):
            z=a[i][k]%q;a[i]=[(u-z*v)%q for u,v in zip(a[i],a[j])]
        j+=1
        if j==len(a):break
    return j
def coefficient(sh,w,t,ds,m,q):
    a,b,c,e=sh; u=a-1-w+t+ds[0];v=b-1-t+ds[1]; c-=ds[2];e-=ds[3]
    if min(u,v,c,e)<0 or u+v!=c+e:return 0
    # convolution repeated multiplication from polynomials (1+z)^c*(1+m*z)^e
    p=[1]
    for f in [1]*c+[m]*e:
        r=[0]*(len(p)+1)
        for j,z in enumerate(p):r[j]=(r[j]+z)%q;r[j+1]=(r[j+1]+f*z)%q
        p=r
    return p[v]
def matrix(sh,w,m,q):
    return [[coefficient(sh,w,t,[w*(j==i) for i in range(4)],m,q) for j in range(4)] for t in range(w+1)]
found=[];incs=0;unique=set();comm=0;allpr=set()
for row in d['factor_ledger']:
    sh=tuple(row['shape']); R=int(row['resultant_gcd']); C=int(row['bezout_gcd']); f=Poly(row['f'],x,domain=ZZ)
    fac={int(p):int(e) for p,e in row['factorization'].items()}
    require(math.prod(p**e for p,e in fac.items())==R and R%C==0,'product/gcd')
    require(all(cert(p) for p in fac),'prime factors')
    allpr.update(fac)
    primes=[p for p in fac if p>max(sh)]
    require(all(C%p==0 for p in primes),'compact retains candidates')
    incs+=len(primes);unique.update(primes)
    for q in primes:
        for m in roots(f,q):
            require(coefficient(sh,0,0,[0]*4,m,q)==0,'K0')
            M=matrix(sh,2,m,q)
            if rank(M,q)!=3:continue
            a,b,c,e=sh
            h=[-m*a*(a+1),b*(b+1),(m-1)*c*(c-1),-m*(m-1)*e*(e-1)]
            require(any(v%q for v in h) and all(sum(u*v for u,v in zip(z,h))%q==0 for z in M),'kernel')
            M=matrix(sh,4,m,q)
            # active variables: reciprocal A/B and direct C/D have coefficient availability; reciprocal a=3 handled separately
            active=[j for j,t in enumerate(sh) if t>=4]
            A=[[r[j] for j in active] for r in M]
            rhs=[]
            for t in range(5):
                z=sum(h[i]*h[j]*coefficient(sh,4,t,[2*(k==i or k==j) for k in range(4)],m,q) for i,j in combinations(range(4),2))
                if a<4:z+=h[0]**2*M[t][0]
                rhs.append(-z%q)
            r=rank(A,q);s=rank([v+[z] for v,z in zip(A,rhs)],q)
            if r==s:found.append((sh,q,m,r,s))
expected=[(tuple(r['shape']),int(r['q']),int(r['m0']),r['r'],r['s']) for r in d['consistent_exceptions']]
require(Counter(found)==Counter(expected),'exact root ledger')
print(json.dumps({'status':'PASS','rows':len(d['factor_ledger']),'all_distinct_factors':len(allpr),'proper_incidence':incs,'proper_unique':len(unique),'roots':len(found),'root_le307':sum(r[1]<=307 for r in found),'root_gt307':sum(r[1]>307 for r in found),'compact_max_bits':max(int(r['bezout_gcd']).bit_length() for r in d['factor_ledger']),'recursive_lucas_nodes':proof},sort_keys=True))
