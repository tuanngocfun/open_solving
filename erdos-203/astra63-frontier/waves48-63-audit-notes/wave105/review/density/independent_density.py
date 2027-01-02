from pathlib import Path
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, lcm, isqrt
import json, time

SRC=Path(__file__).resolve().parents[2]/'src'
PERIOD=1057002999212160000
def factor(n):
    f=[]
    d=2
    while d*d<=n:
        if n%d==0:
            a=0
            while n%d==0:n//=d;a+=1
            f.append((d,a))
        d+=1 if d==2 else 2
    if n>1:f.append((n,1))
    return f

def order_direct(b,p):
    for e in range(1,p):
        if pow(b,e,p)==1:return e
    raise ValueError((b,p))

def small_pool(n):
    a=gcd(2**n-1,3**n-1)
    factors=factor(a)
    out=[]
    for p,v in factors:
        o2,o3=order_direct(2,p),order_direct(3,p)
        out.append((p,o2,o3,lcm(o2,o3)))
    return out

def masks(p,e,m):
    d=gcd(e,m)
    # quotient projection obtained by grouping images under raising to e/d
    mp=defaultdict(int)
    for i in range(m):
        x=pow(2,i,p)
        for j in range(m):
            h=pow(x*pow(3,j,p)%p,e//d,p)
            mp[h]|=1<<(m*i+j)
    if len(mp)!=d:raise ValueError((p,e,m,d,len(mp)))
    if set(x.bit_count() for x in mp.values())!={m*m//d}: raise ValueError('unequal fibres')
    return tuple(sorted(mp.values()))

def quotient(rows,L,m):
    fs=(1<<(m*m))-1
    centers=[]
    groups=defaultdict(Fraction)
    for p,o2,o3,e in rows:
        f=masks(p,e,m)
        if p in (5,7,11,13) and m%e==0:centers.append(f)
        else:groups[f]+=Fraction(gcd(e,m),e)
    denom=lcm(*(x.denominator for x in groups.values())) if groups else 1
    ints=[(f,int(w*denom)) for f,w in groups.items()]
    ans=-1; u_best=None; states=0
    for cc in product(*(f+(0,) for f in centers)):
        states+=1
        u=0
        for c in cc:u|=c
        r=fs^u
        val=u.bit_count()*denom+sum(w*max((b&r).bit_count() for b in f) for f,w in ints)
        if val>ans:ans=val;u_best=u.bit_count()
    return dict(bound=str(Fraction(ans,m*m*denom)),groups=len(groups),center_states=states,worst_U_size=u_best)

def exact_max(rows,L):
    fs=[masks(p,e,L) for p,_,_,e in rows]
    # simultaneous translation transitive on first fibre: can fix one.
    if not fs:return 0,1
    count=1
    for f in fs[1:]:count*=len(f)
    if count>2_000_000:return None,count
    unions={fs[0][0]}
    for f in fs[1:]:
        unions={u|m for u in unions for m in f}
    return max(u.bit_count() for u in unions),count

def prime_sieve(n):
    s=bytearray(b'\x01')*(n+1);s[0:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return s

def regrow(n,L):
    s=prime_sieve(n);out=[]
    for p in range(5,n+1,2):
        if not s[p] or pow(2,L,p)!=1 or pow(3,L,p)!=1:continue
        orders=[]
        for b in (2,3):
            e=p-1
            for r,_ in factor(e):
                while e%r==0 and pow(b,e//r,p)==1:e//=r
            if pow(b,e,p)!=1:raise ValueError((b,e,p))
            orders.append(e)
        out.append((p,*orders,lcm(*orders)))
    return out

def peel(rows,L):
    z={}
    for q,_ in factor(L):
        powers=[]
        for _,_,_,e in rows:
            if e%q:continue
            d=1
            while e%q==0:d*=q;e//=q
            powers.append(d)
        if powers:z[str(q)]=dict(count=len(powers),sum=str(sum((Fraction(1,d) for d in powers),Fraction())))
    return z

if __name__=='__main__':
    start=time.monotonic()
    original=json.loads((SRC/'track7_crt_density_report.json').read_text())
    out={'small':{}}
    for L in (12,24,36,60,120,360):
        rows=small_pool(L)
        fr=sum((Fraction(1,t[3]) for t in rows),Fraction())
        ex,c=exact_max(rows,L)
        out['small'][L]={'rows':rows,'sum_inv_e':str(fr),'exact_max':ex,'orbits':c,'peel':peel(rows,L)}
        src=original['held_out_complete_period_pools'][str(L)]
        assert str(fr)==src['sum_inv_e']
        if src['exact_global_crosscheck'] is not None: assert ex==src['exact_global_crosscheck']['exact_max_covered']
        print('L',L,'sum',fr,'exact',ex,flush=True)
    rows=regrow(5_000_000,PERIOD)
    old=[tuple(map(int,x.split())) for x in (SRC/'w103_ultra_hp19_pool_5m.tsv').read_text().splitlines()[1:] if x.strip()]
    out['5M_census']={'count':len(rows),'exact_match':rows==old}
    print('5M exact match',rows==old,len(rows),flush=True)
    # The m=60 computation covers all 5,005 center states; no inherited masks/weights.
    q=quotient(rows,PERIOD,60)
    out['5M_M60']=q
    out['5M_peel']=peel(rows,PERIOD)
    out['elapsed']=round(time.monotonic()-start,3)
    print(q,flush=True)
    Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
