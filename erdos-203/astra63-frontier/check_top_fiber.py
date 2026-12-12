"""Small exact checks for top-digit geometry and direction-specific GCDs."""
from itertools import combinations, product
from math import gcd, isqrt

def directions(q):
    return [(1,t) for t in range(q)] + [(0,1)]

def counts(q, top):
    lines = [
        sum(1 << (q*x+y) for x,y in product(range(q), repeat=2)
            if (a*x+b*y-z) % q == 0)
        for a,b in directions(q) for z in range(q)
    ]
    full = (1 << (q*q))-1
    out = {}
    for count in range(1,top+1):
        n = 0
        for cs in combinations(range(len(lines)),count):
            mask = 0
            for i in cs:
                mask |= lines[i]
            if mask == full:
                n += 1
                dirs = [i//q for i in cs]
                assert len(set(dirs)) == q+1 or any(dirs.count(i) == q for i in set(dirs))
        out[count] = n
    return out

def factors(n):
    ans = set()
    d=2
    while d*d<=n:
        while n%d==0:
            ans.add(d)
            n//=d
        d+=1
    if n>1:
        ans.add(n)
    return ans

def gcd_filter(q,m,kernel):
    def diff(u,v):
        return abs(2**(m*max(0,u))*3**(m*max(0,v)) -
                   2**(m*max(0,-u))*3**(m*max(0,-v)))
    a,b=kernel
    # Basis for preimage of the one-dimensional K.
    x,y=a,b
    basis=((1,y),(0,q)) if x else ((0,1),(q,0))
    return factors(gcd(*(diff(*uv) for uv in basis))) - factors(gcd(2**m-1,3**m-1)) - {2,3}

def scan(q,m):
    pool = factors(gcd(2**(q*m)-1,3**(q*m)-1)) - factors(gcd(2**m-1,3**m-1))
    by_dir = {}
    for a,b in directions(q):
        by_dir[a,b] = {p for p in pool if pow(2,m*a,p)*pow(3,m*b,p)%p == 1}
    assert set.union(*by_dir.values()) == pool
    assert sum(map(len,by_dir.values())) == len(pool)
    for direction,bucket in by_dir.items():
        assert gcd_filter(q,m,direction) == bucket
    return {k:sorted(v) for k,v in by_dir.items() if v}

if __name__ == "__main__":
    print("Exhaustive low-line covers q=5:", counts(5,7))
    for q,m in ((5,4),(5,12),(5,20),(7,4),(7,6),(7,14),(11,12)):
        print(f"q={q}, M={m}: {scan(q,m)}")

def joint_order(p):
    assert all(p%d for d in range(2, isqrt(p)+1))
    e=p-1
    for r in factors(e):
        while e%r==0 and pow(2,e//r,p)==pow(3,e//r,p)==1:
            e//=r
    return e

def kernel_label(p,e,q):
    x,y=pow(2,e//q,p),pow(3,e//q,p)
    return next((d for d in range(q) if pow(x,d,p)==y),'inf') if x!=1 else 'inf'

gadget=(11,31,61,71,487,4861,9721,19441)
E={p:joint_order(p) for p in gadget}
assert E == {11:10,31:30,61:60,71:35,487:486,4861:4860,9721:4860,19441:4860}
t5={p:kernel_label(p,e,5) for p,e in E.items() if e%5==0}
t243={p for p,e in E.items() if e%243==0}
assert sorted(t5.values(),key=str) == [0,1,1,2,3,4,'inf']
assert {p for p,s in t5.items() if s=='inf'}=={4861}
assert t243-set(t5)=={487}
assert len(t243-set(t5))+1 < 3
if __name__=='__main__':
    print('Double-peeling gadget: 5-directions', t5, '; 3^5-top set',sorted(t243))

def dense_regression(limit=500_000):
    from array import array
    spf=array('I',range(limit+1))
    for p in range(2,isqrt(limit)+1):
        if spf[p]==p:
            for n in range(p*p,limit+1,p):
                if spf[n]==n: spf[n]=p
    def v(n):
        out={}
        while n>1:
            p=spf[n]
            out[p]=out.get(p,0)+1
            n//=p
        return out
    live={}
    exceptions={23,71,9721,19441}
    for p in range(5,limit+1):
        if spf[p]!=p: continue
        e=p-1
        if p not in exceptions and any(pow(2,e//s,p)==pow(3,e//s,p)==1 for s in v(e)):
            continue
        e=joint_order(p) if p in exceptions else e
        if (e%5==0 or e%243==0) and p not in E: continue
        live[p]=(e,v(e))
    while True:
        top={}
        for e,valuations in live.values():
            for s,j in valuations.items():
                if s not in top or j>top[s][0]:
                    top[s]=j,1
                elif j==top[s][0]:
                    top[s]=j,top[s][1]+1
        kill={s:j for s,(j,b) in top.items() if s not in {3,5} and 2*b<3*s+1}
        reduced={p:(e,w) for p,(e,w) in live.items() if all(w.get(s)!=j for s,j in kill.items())}
        if len(reduced)==len(live): break
        live=reduced
    assert all(count>=s+1 for s,(_,count) in top.items())
    assert (len(live),max(e for e,_ in live.values()),sum(10**9//e for e,_ in live.values())) == (1804,499902,1332699210)
    assert exceptions == {p for p,(e,_) in live.items() if e!=p-1}
    assert set(E).issubset(live)
    assert max(top)==73
    print('Dense regression: 1804 rows, max order 499902, density >=1.332699210, 4 non-full-order rows.')

if __name__=='__main__':
    dense_regression()
