from pathlib import Path
from math import isqrt
L=1057002999212160000
N=1000000
sieve=bytearray([1])*(N+1)
sieve[0]=sieve[1]=0
for p in range(2,isqrt(N)+1):
    if sieve[p]:
        for j in range(p*p,N+1,p): sieve[j]=0
rows=[tuple(map(int,line.split())) for line in (Path(__file__).parent.parent/'scaling/ultra_hp19_pool.tsv').read_text().splitlines()[1:]]
actual=[p for p in range(5,N+1) if sieve[p] and pow(2,L,p)==pow(3,L,p)==1]
if actual != [p for p,e in rows]: raise RuntimeError('pool mismatch')
for p,e in rows:
    if not ((p-1)%e==0 and L%e==0 and pow(2,e,p)==pow(3,e,p)==1): raise RuntimeError('invalid order')
    z=e
    for d in range(2,isqrt(z)+1):
        if z%d==0:
            if pow(2,e//d,p)==pow(3,e//d,p)==1: raise RuntimeError('not minimal')
            while z%d==0:z//=d
    if z>1 and pow(2,e//z,p)==pow(3,e//z,p)==1: raise RuntimeError('not minimal')
S={1}
for p in (2,3,5,7,11,13,17):
    R=set()
    for x in S:
        while x<=50_000_000:
            R.add(x);x*=p
    S=R
print('prime count',sum(sieve),'eligible',len(actual),'max',actual[-1],'valid minimal orders',len(rows))
print('smooth count',len(S),'multiples of 12',sum(not (x%12) for x in S))
