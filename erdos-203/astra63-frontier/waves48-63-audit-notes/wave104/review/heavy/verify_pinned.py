"""Offline replay of factor and primality evidence without external factoring or sympy."""
import collections, itertools, json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
fx=json.loads((ROOT/'factorization.json').read_text())
ps=json.loads((ROOT/'primality.json').read_text())
cert={int(p):x for p,x in ps.items()}
done=set()
def check(ok,msg):
    if not ok: raise ValueError(msg)
def mr64(n):
    if n<2:return False
    if n%2==0:return n==2
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=n
        if not a:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(1,s):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
def prove(n):
    if n in done:return
    c=cert[n]
    if n<2**64:
        check(c=={'method':'MR64'} and mr64(n),f'MR64 {n}')
    else:
        check(c['method']=='Lucas',f'method {n}')
        f={int(p):e for p,e in c['factors'].items()}
        check(all(type(e) is int and e>0 and 2<=p<n for p,e in f.items()),f'factor range {n}')
        check(math.prod(p**e for p,e in f.items())==n-1,f'product {n}')
        for p in f:prove(p)
        a=c['a']
        check(1<a<n and pow(a,n-1,n)==1,f'Fermat {n}')
        check(all(math.gcd(pow(a,(n-1)//p,n)-1,n)==1 for p in f),f'Lucas {n}')
    done.add(n)
factors={int(n):{int(p):e for p,e in ff.items()} for n,ff in fx['factors'].items()}
for n,f in factors.items():
    check(all(type(e) is int and e>0 and p>3 for p,e in f.items()),f'normalized {n}')
    check(math.prod(p**e for p,e in f.items())==n,f'product {n}')
    for p in f:prove(p)
check(done==set(cert),'extra certificates')
expected={}
for i,j in itertools.product(range(40),range(-49,50)):
    if i==0 and j<=0:continue
    d=abs(2**i*3**max(j,0)-3**max(-j,0))
    v=d
    while v%2==0:v//=2
    while v%3==0:v//=3
    expected[i,j]=(d,v)
actual={(i,j):(int(d),int(v)) for i,j,d,v in fx['classes']}
check(actual==expected and len(fx['classes'])==len(expected)==3910,'canonical classes')
check(set(factors)=={v for d,v in expected.values()},'factor keys')
hits=collections.Counter(p for d,v in expected.values() for p in factors[v])
points=[2**i*3**j for i,j in itertools.product(range(40),range(50))]
weights={p:max(collections.Counter(x%p for x in points).values()) for p in hits}
expected_tsv='prime\tweight\tdiff_class_hits\n'+''.join(f'{p}\t{weights[p]}\t{hits[p]}\n' for p in sorted(hits))
check((ROOT/'heavy_weights.tsv').read_text()==expected_tsv,'weights')
check(len(hits)==5170 and sum(w>=3 for w in weights.values())==962 and sum(w-1 for w in weights.values())==9746,'summary')
print(f'PASS: {len(expected)} classes, {len(factors)} unique normalized values including 1, {len(hits)} heavy, {len(done)} primality certificate nodes')
