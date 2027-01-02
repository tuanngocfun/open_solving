from pathlib import Path
from fractions import Fraction
from math import gcd, lcm, isqrt
import json
base=Path('/tmp/w106/input/data')
rows=[tuple(r) for r in json.loads((base/'census_35000.json').read_text())['support']]
repo=Path('/tmp/w106/repo/erdos-203/combined-screen/data/order35000_pool.txt')
baseline=sorted(tuple(map(int,line.split())) for line in repo.read_text().splitlines())
if sorted(rows)!=baseline or len(rows)!=len(set(rows)): raise ValueError('support mismatch')
for n in [10000,20000]:
    current=[tuple(r) for r in json.loads((base/f'census_{n}.json').read_text())['support']]
    if sorted(current)!=sorted((p,e) for p,e in rows if e<=n): raise ValueError('checkpoint mismatch')
def trial_factors(n):
    f=[]
    k=2
    while k*k<=n:
        if n%k==0:
            f.append(k)
            while n%k==0:n//=k
        k+=1
    if n>1:f.append(n)
    return f
def order(a,p):
    e=p-1
    for q in trial_factors(e):
        while e%q==0 and pow(a,e//q,p)==1:e//=q
    return e
for p,e in rows:
    if trial_factors(p)!=[p] or lcm(order(2,p),order(3,p))!=e:raise ValueError((p,e))
density={}
for a,b in [(1350,10000),(10000,35000)]:
    selected=[(p,e) for p,e in rows if a<e<=b]
    grouped={d:sum(Fraction(d,e) for p,e in selected if gcd(e,36)==d) for d in [1,2,3,4,6,9,12,18,36]}
    pct=100*sum(grouped[d] for d in [12,18,36])/sum(grouped.values())
    density[f'{a}_{b}']={'count':len(selected),'decimal_pct':format(float(pct),'.9f')}
d=32760
g=gcd(pow(2,d)-1,pow(3,d)-1)
res=g
factors=[]
for p,e in rows:
    if d%e==0:
        n=0
        while res%p==0:res//=p;n+=1
        factors.append((p,n))
if res!=1:raise ValueError('nonunit')
print(json.dumps({'rows':len(rows),'pmax':max(p for p,e in rows),'order_checks':len(rows),'baseline_equal':True,'density':density,'L32760':{'gcd':str(g),'bits':g.bit_length(),'factor_count':len(factors),'residual':res}},indent=2))
